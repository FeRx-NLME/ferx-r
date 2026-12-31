use extendr_api::prelude::*;

/// mimalloc rather than the system allocator for the package's Rust code: an estimation
/// allocates many small, short-lived buffers per subject per evaluation. Measured with
/// `ferx_fit(threads = 1)` on the bundled examples, 2–5.5% fewer instructions per fit with
/// identical results (FeRx-NLME/ferx-core#2549). The ferx CLI has used it since ferx-core #2435; the
/// engine library leaves the choice to its embedder, which is this package.
///
/// It governs only allocations made by Rust. R's own objects are allocated by R, and every
/// value handed to R is copied into an R allocation, so no pointer crosses allocators.
/// `local_dynamic_tls` (Cargo.toml) is what lets it load inside R at all.
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;
use ferx_core::cancel::CancelFlag;
use ferx_core::io::datareader::SelectionFilter;
use ferx_core::parser::model_parser::{
    DataBindings, LevelBinding, LevelBindings, LevelContrast, ParseBindings,
};
use ferx_core::types::*;
use nalgebra::DMatrix;
use std::collections::HashMap;
use std::path::Path;

// ---------------------------------------------------------------------------
//  R interrupt polling
// ---------------------------------------------------------------------------
//
// When R is running long native code it cannot respond to Ctrl-C — R's SIGINT
// handler only sets a flag that is checked on re-entry into R. To make our
// fit cancellable we:
//   1. Spawn the fit on a worker thread with a shared CancelFlag.
//   2. Poll on the main (R) thread via `pending_interrupt()`, which wraps
//      `R_CheckUserInterrupt` in `R_ToplevelExec` so the longjmp is contained
//      (avoids UB from skipping Rust frames).
//   3. When an interrupt is pending, flip the cancel flag and let the worker
//      exit cooperatively; ferx_core::fit returns Err("cancelled by user").
//
// Declared here rather than pulling libR-sys to keep the dependency surface
// small. These symbols are stable parts of R's public API (R.h / Rinterface.h).
// Raising has its own extern block, inside `mod raise` below.

extern "C" {
    fn R_CheckUserInterrupt();
    fn R_FlushConsole();
    fn R_ToplevelExec(
        fun: extern "C" fn(*mut std::ffi::c_void),
        data: *mut std::ffi::c_void,
    ) -> std::ffi::c_int;
}

extern "C" fn check_interrupt_cb(_: *mut std::ffi::c_void) {
    unsafe { R_CheckUserInterrupt() };
}

/// Returns true if an R interrupt (Ctrl-C) is pending. Safe to call repeatedly
/// on the R main thread — does not longjmp because the check is wrapped in
/// `R_ToplevelExec`.
fn pending_interrupt() -> bool {
    unsafe { R_ToplevelExec(check_interrupt_cb, std::ptr::null_mut()) == 0 }
}

// ---------------------------------------------------------------------------
//  Raising an R error: once, from one place, after the body has returned
// ---------------------------------------------------------------------------
//
// `Rf_error` does two awkward things. It reads its first argument as a printf
// *format* string, and it longjmps: Rust frames between here and R's context
// are skipped, so every local alive at the call leaks and no destructor runs.
//
// Both used to happen inside the entry points, with the engine's message as the
// format. A `%` in that text - `ignore = DV < 5%`, a `CV%` column, a path like
// `my%20data.csv` - was read as a conversion against arguments that do not
// exist: a garbled message for `%d`, an aborted R session for `%s` (ferx-r
// #388). And the parsed model plus the population read from the CSV were still
// alive at every one of those calls (ferx-r #389).
//
// So no body raises. Every `#[extendr]` function is
//
//     fn ferx_rust_x(..) -> List {
//         entry(move || { ..; Ok(value) })
//     }
//
// and each failure inside is a `return Err(msg)`. `entry` lets that closure's
// frame return - dropping its locals, and the moved-in arguments with it - and
// only then raises.
//
// And `entry` does not longjmp either (ferx-r #394). extendr's generated
// wrapper (`extendr-macros-0.9.0/src/wrappers.rs:248-258`) converts every
// argument SEXP to an `Robj` - which puts it on R's precious list - inside a
// `catch_unwind` closure of its own, one frame *outside* the glue function.
// An `Rf_error` from `entry` jumped over that closure too, so the arguments
// were never unprotected: fresh 200,000-element `settings_keys` /
// `settings_values` vectors stayed alive after every refused call, for the
// rest of the session. A Rust unwind is what that closure's destructors do run
// for, so `entry` hands the message to extendr as a panic payload: the unwind
// drops the argument `Robj`s on its way out, and extendr raises the message
// once its closure has returned (`wrappers.rs:264-286`).
//
// Most of that shape is held by the compiler - the `throw_r_error` shadow and
// `mod raise` below - and tools/check-glue-raise.sh holds what is left.

/// The only scope in which an R error is raised, and in which `Rf_error`
/// exists.
///
/// `Rf_error` is declared in here, rather than in the file-scope extern block
/// above, so that the rest of lib.rs cannot name it. `unsafe {
/// Rf_error(c.as_ptr()) }` in a body nine thousand lines down - #388
/// reintroduced, with the message as the format again - is `error[E0425]` on
/// every machine rather than a review finding, and the way around it,
/// `raise::Rf_error(..)`, is `error[E0603]`: a private item of a private
/// module. Nothing calls it any more (`raise_verbatim` unwinds instead, #394),
/// but the declaration stays so that the name keeps meaning "only in here" -
/// tools/check-glue-raise.sh refuses it anywhere else.
///
/// Same guarantee the `throw_r_error` shadow gives, by the other route - a
/// shadow hides a name the prelude hands this file, a module hides one the
/// file declares itself.
mod raise {
    extern "C" {
        #[allow(dead_code)]
        fn Rf_error(fmt: *const std::ffi::c_char, ...) -> !;
    }

    /// The text of the refusal in flight, `%`-escaped. Owned here rather than
    /// by the panic payload because extendr raises without dropping the
    /// payload: a `String` payload would leave a message-sized allocation
    /// behind per refusal, on top of the copy of the text extendr makes and
    /// never frees either. A `&'static str` into this buffer costs 16 bytes.
    ///
    /// Overwritten by the next refusal only. extendr copies the text out
    /// (`(*s).to_string()`, `wrappers.rs:275-276`) before it raises, and R is
    /// single-threaded, so nothing reads the old text after it is replaced.
    static IN_FLIGHT: std::sync::Mutex<String> = std::sync::Mutex::new(String::new());

    /// `msg` with every `%` doubled, for extendr-api 0.9.0's `throw_r_error`,
    /// which hands its argument to `Rf_error` as the *format* string
    /// (`src/thread_safety.rs:51-58`). `%%` is the one conversion that takes no
    /// argument and prints a single `%`, so the message still reaches R byte
    /// for byte - the #388 fix, moved from a `"%s"` format this file owned to
    /// an escape of the format extendr passes.
    ///
    /// Correct for 0.9.0 only. extendr `main` (`b0cb8a81`, extendr/extendr#1058,
    /// unreleased at 0.9.0) passes the text as a `"%s"` argument instead, and
    /// there every `%` doubled here would print as `%%`. tools/check-glue-raise.sh
    /// refuses a Cargo.lock whose extendr-api is not 0.9.0, so the upgrade
    /// cannot land without passing by this function; when it does, drop the
    /// doubling. tests/testthat/test-glue-percent.R is the behavioural guard.
    ///
    /// Bytes at and after an interior NUL are dropped: C would stop there
    /// anyway, and extendr's `CString::new(s).unwrap()` - outside any
    /// `catch_unwind` - would abort the session on one.
    pub(super) fn format_escaped(msg: &str) -> String {
        // A NUL byte is always a char boundary, so the slice cannot panic.
        let len = msg.find('\0').unwrap_or(msg.len());
        msg[..len].replace('%', "%%")
    }

    /// Raise `msg` as an R error whose message is `msg`, byte for byte, by
    /// unwinding into extendr's wrapper and letting it raise - see the banner
    /// above for why that and not `Rf_error` (#394).
    ///
    /// `resume_unwind`, not `panic!`: it skips the panic hook, so a refusal
    /// prints nothing to stderr and the console stays clean (#385).
    ///
    /// `msg` is dropped before the unwind starts. What the raise leaves behind
    /// is extendr's copy of the text and a 16-byte payload - message-sized,
    /// never argument-sized.
    ///
    /// Called from `entry` and nowhere else.
    pub(super) fn raise_verbatim(msg: String) -> ! {
        let escaped = format_escaped(&msg);
        drop(msg);
        let text: &'static str = {
            let mut slot = IN_FLIGHT.lock().unwrap_or_else(|e| e.into_inner());
            *slot = escaped;
            // SAFETY: the buffer is a static and is not written again until
            // the next refusal, by which time extendr has copied this text out
            // and raised it (see `IN_FLIGHT`).
            unsafe { &*(slot.as_str() as *const str) }
        };
        std::panic::resume_unwind(Box::new(text))
    }
}

use raise::raise_verbatim;

// Every refusal is an unwind now, and `entry`'s own `catch_unwind` was one
// before that. Under `panic = "abort"` - a `CARGO_PROFILE_RELEASE_PANIC=abort`,
// `-C panic=abort` in RUSTFLAGS - each of them would end the R session instead
// of raising an error, so such a build is refused rather than shipped.
#[cfg(panic = "abort")]
compile_error!(
    "ferx's glue raises R errors by unwinding into extendr's wrapper (ferx-r #394); \
     build with panic = \"unwind\""
);

/// The text a panic carried. The `&str` and `String` payloads - between them
/// everything `panic!` produces - are read the way extendr reads them
/// (`extendr-macros-0.9.0/src/wrappers.rs:277-283`), so a panic that used to
/// reach R through extendr still reads the same.
///
/// A payload that is neither (`panic_any`, a foreign `resume_unwind`) carries
/// no text, and there extendr names the function instead:
/// `format!("User function panicked: {}", r_name)`. `entry` is one function for
/// all 45 of them, so `at` - the `#[track_caller]` location of the `entry(`
/// call - stands in for the name and points at the entry point's own line.
///
/// The payload is dropped here rather than left to a scope the longjmp skips.
fn panic_message(
    payload: Box<dyn std::any::Any + Send>,
    at: &std::panic::Location<'_>,
) -> String {
    let msg = if let Some(s) = payload.downcast_ref::<&str>() {
        (*s).to_string()
    } else if let Some(s) = payload.downcast_ref::<String>() {
        s.clone()
    } else {
        format!(
            "ferx: the engine panicked without a message, in the entry point at {}:{}",
            at.file(),
            at.line()
        )
    };
    drop(payload);
    msg
}

/// Run one `#[extendr]` body and raise what it refused - or what panicked
/// under it - as an R error, from here, after its frame has returned.
///
/// The `catch_unwind` sits inside extendr's own (`wrappers.rs:255`), which
/// hands a panic's text to `throw_r_error` as its format string; catching
/// first means extendr never sees a raw one. What it does see is the unwind
/// `raise_verbatim` starts with the text already `%`-escaped for it - and that
/// unwind, unlike an `Rf_error`, lets extendr drop the argument `Robj`s it
/// protected before it raises (#394).
///
/// `#[track_caller]` so that a panic carrying no text can still say which of
/// the 45 entry points it came out of - see `panic_message`.
///
/// A refusal recorded during this call - by `engine_refusal` with ferx-core's
/// code, or by `argument_refusal` with an empty one (ferx-r #517) - is handed
/// on to `RAISED_DIAGNOSTIC` here, and only when its text is the text being
/// raised; every raise overwrites that slot, so it never outlives the next one.
/// A panic is recorded here as `RecordKind::Panic` (ferx-r #521): whatever the
/// body recorded before it panicked is not what is being raised.
#[track_caller]
fn entry<T>(f: impl FnOnce() -> Result<T, String>) -> T {
    take_slot(&PENDING_DIAGNOSTIC);
    let msg = match std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)) {
        Ok(Ok(value)) => return value,
        Ok(Err(msg)) => msg,
        Err(payload) => {
            take_slot(&PENDING_DIAGNOSTIC);
            failure_refusal(
                RecordKind::Panic,
                panic_message(payload, std::panic::Location::caller()),
            )
        }
    };
    let raised = take_slot(&PENDING_DIAGNOSTIC).filter(|d| d.text == msg);
    *RAISED_DIAGNOSTIC.lock().unwrap_or_else(|e| e.into_inner()) = raised;
    raise_verbatim(msg)
}

/// What a refusal carrying ferx-core's own diagnostic code hands R beside its
/// text (ferx-r #498): the condition `.ferx_engine_error()` builds from it
/// takes the code from the engine instead of re-validating the model to find
/// one. `text` is the raised message, byte for byte - R uses the record only
/// for the condition whose message it is, and builds that message from
/// `text`. `message` is `text` with a suggestion the engine folded into it
/// left out, for showing `suggestion` beside it without repeating it (#504).
#[derive(Clone)]
struct EngineDiagnostic {
    kind: RecordKind,
    text: String,
    message: String,
    code: String,
    block: Option<String>,
    line: Option<usize>,
    suggestion: Option<String>,
}

/// What a record says the raised failure was, so R need not infer it from the
/// code (ferx-r #521). Only `Engine` is about the model or the data; for the
/// other three `.ferx_engine_error()` never re-validates, because a validation
/// finding cannot be the cause of a refusal of the call, a cancelled run or a
/// panic, and the single-error fallback would attach one to it regardless.
#[derive(Clone, Copy)]
enum RecordKind {
    /// ferx-core refused the model or the data, with its own code.
    Engine,
    /// The glue refused its own call: an argument or a `settings` entry (#517).
    Call,
    /// The user interrupted the run (Ctrl-C).
    Cancelled,
    /// The engine panicked, on the worker thread or under `entry`.
    Panic,
}

impl RecordKind {
    fn as_str(self) -> &'static str {
        match self {
            RecordKind::Engine => "engine",
            RecordKind::Call => "call",
            RecordKind::Cancelled => "cancelled",
            RecordKind::Panic => "panic",
        }
    }
}

/// Recorded by `engine_refusal`, `argument_refusal` or `failure_refusal`
/// during an entry point's body.
static PENDING_DIAGNOSTIC: std::sync::Mutex<Option<EngineDiagnostic>> =
    std::sync::Mutex::new(None);
/// The record of the refusal `entry` last raised, if it carried one; read and
/// cleared by `ferx_rust_take_engine_diagnostic()`.
static RAISED_DIAGNOSTIC: std::sync::Mutex<Option<EngineDiagnostic>> =
    std::sync::Mutex::new(None);

fn take_slot(slot: &std::sync::Mutex<Option<EngineDiagnostic>>) -> Option<EngineDiagnostic> {
    slot.lock().unwrap_or_else(|e| e.into_inner()).take()
}

/// The text an entry point raises for an `EngineError` (ferx-core #1746):
/// `prefix` and the error's `Display`, exactly as when the error was a
/// `String`. When ferx-core has a code for the refusal, its diagnostic is
/// recorded for `entry` to hand to R; without one, R re-validates as before.
fn engine_refusal(prefix: &str, e: ferx_core::EngineError) -> String {
    let text = format!("{prefix}{e}");
    if let Some(code) = e.code() {
        let context = e.context().map(|c| format!("{c}: ")).unwrap_or_default();
        *PENDING_DIAGNOSTIC.lock().unwrap_or_else(|e| e.into_inner()) = Some(EngineDiagnostic {
            kind: RecordKind::Engine,
            message: format!("{prefix}{context}{}", e.message()),
            code: code.to_string(),
            block: e.block().map(str::to_string),
            line: e.diagnostic().and_then(|d| d.line),
            suggestion: e.suggestion().map(str::to_string),
            text: text.clone(),
        });
    }
    text
}

/// `prefix` and `text`, for a refusal raised further down and prefixed on its
/// way out. A diagnostic recorded for `text` is prefixed the same way, so
/// `entry()` still finds it by its text and hands R its code; a plain
/// `format!` there dropped the code (#676 review round 2).
fn prefix_refusal(prefix: &str, text: String) -> String {
    let mut slot = PENDING_DIAGNOSTIC.lock().unwrap_or_else(|e| e.into_inner());
    if let Some(d) = slot.as_mut() {
        if d.text == text {
            d.text = format!("{prefix}{}", d.text);
            d.message = format!("{prefix}{}", d.message);
        }
    }
    format!("{prefix}{text}")
}

/// The text an entry point raises when it refuses its own call - an argument
/// or a `settings` entry - rather than the model or the data (ferx-r #517).
/// It is recorded with an empty code, which tells `.ferx_engine_error()` there
/// is nothing to re-validate: re-running validation on the model and data
/// would find whatever is wrong with *them*, and the single-error fallback
/// used to attach that finding's code to this refusal ("setting `sir`
/// conflicts with a dedicated ferx_fit() argument [E_IOV_MISSING_OCC]").
fn argument_refusal(text: String) -> String {
    failure_refusal(RecordKind::Call, text)
}

/// The text an entry point raises for a failure that is neither the model nor
/// the data - a refusal of the call, a cancelled run, a panic - recorded with
/// its `kind` and an empty code, so `.ferx_engine_error()` does not go looking
/// for a validation finding to blame it on (ferx-r #517, #521).
fn failure_refusal(kind: RecordKind, text: String) -> String {
    coded_refusal(kind, "", text)
}

/// The text an entry point raises for a refusal this glue makes itself, with
/// its record: `message`, plus ` [CODE]` when `code` is not empty (as an
/// `EngineError` with a code displays), recorded with `kind` and `code`. An
/// empty `code` is `failure_refusal`'s record, its text `message` unchanged.
fn coded_refusal(kind: RecordKind, code: &str, message: String) -> String {
    let text = if code.is_empty() { message.clone() } else { format!("{message} [{code}]") };
    *PENDING_DIAGNOSTIC.lock().unwrap_or_else(|e| e.into_inner()) = Some(EngineDiagnostic {
        kind,
        message,
        code: code.to_string(),
        block: None,
        line: None,
        suggestion: None,
        text: text.clone(),
    });
    text
}

/// What `ferx_rust_fit`'s worker came back with, as the fit or the text to
/// raise. A cancelled run and a worker panic are recorded as such, so R does
/// not label either with a validation finding about the model (#521); an
/// engine error goes to `refuse`. Generic over the error so that
/// `ferx_rust_test_fit_outcome` can drive the two arms no test can reach
/// through a real fit.
fn fit_outcome<T, E>(
    joined: std::thread::Result<Result<T, E>>,
    cancelled: bool,
    refuse: impl FnOnce(E) -> String,
) -> Result<T, String> {
    match joined {
        Ok(Ok(r)) => Ok(r),
        Ok(Err(_)) if cancelled => Err(failure_refusal(
            RecordKind::Cancelled,
            "ferx_fit: cancelled by user".to_string(),
        )),
        Ok(Err(e)) => Err(refuse(e)),
        Err(_) => Err(failure_refusal(
            RecordKind::Panic,
            "Fit error: worker thread panicked".to_string(),
        )),
    }
}

/// Test hook: raise what `ferx_rust_fit` raises when its worker was
/// `"cancelled"` or `"panicked"` - through `fit_outcome`, the function the fit
/// itself uses - since neither a Ctrl-C nor a panic in the engine can be
/// caused on demand (#521).
///
/// @param case `"cancelled"` or `"panicked"`
/// @return Never returns; the failure arrives in R as an error
/// @keywords internal
#[extendr]
fn ferx_rust_test_fit_outcome(case: &str) -> Robj {
    entry(move || -> Result<Robj, String> {
        let joined: std::thread::Result<Result<Robj, String>> = match case {
            "cancelled" => Ok(Err("cancelled by user".to_string())),
            "panicked" => Err(Box::new("worker panic")),
            other => return Err(format!("unknown case `{other}`")),
        };
        fit_outcome(joined, case == "cancelled", |e| e)
    })
}

/// The record the glue kept for the refusal it raised last, for
/// `.ferx_engine_error()`: ferx-core's diagnostic code (ferx-r #498), or the
/// mark of a refusal of the call itself (ferx-r #517).
///
/// @return `NULL` when that refusal left no record (an uncoded engine or
///   glue failure, which R re-validates); otherwise a list with `kind`
///   (`"engine"`, `"call"`, `"cancelled"` or `"panic"`), `text` (the raised
///   message), `message`, `code`, `block`, `line` (0 when unknown) and
///   `suggestion` (`""` when absent). `code` is `""` for every kind but
///   `"engine"`, which R leaves uncoded without re-validating (#517, #521).
#[extendr]
fn ferx_rust_take_engine_diagnostic() -> Robj {
    entry(move || {
        Ok(match take_slot(&RAISED_DIAGNOSTIC) {
            None => ().into(),
            Some(d) => list!(
                kind = d.kind.as_str(),
                text = d.text,
                message = d.message,
                code = d.code,
                block = d.block.unwrap_or_default(),
                line = d.line.map_or(0i32, |l| l as i32),
                suggestion = d.suggestion.unwrap_or_default()
            )
            .into(),
        })
    })
}

/// Shadows `extendr_api::prelude::throw_r_error`, which the glob import at the
/// top of this file would otherwise bring into scope. An explicit item beats a
/// glob import and `Infallible` has no values, so `throw_r_error(format!(..))`
/// is `error[E0308]` on every machine rather than something only CI notices.
/// Never called; raising goes through `entry`.
#[allow(dead_code)]
fn throw_r_error(never: std::convert::Infallible) -> ! {
    match never {}
}

/// Poll interval for the interrupt-check loop. 100ms keeps Ctrl-C responsive
/// while adding negligible overhead to the worker.
const POLL_MS: u64 = 100;

/// Fit a NLME model to data.
///
/// @param model_path Path to .ferx model file
/// @param data_path Path to NONMEM-format CSV
/// @param method Character vector of estimation methods. A single element runs
///   one stage (e.g. "focei"); multiple elements chain stages, each seeded with
///   the previous stage's converged parameters (e.g. c("saem", "focei")). An
///   empty vector keeps the model file's [fit_options] method (#558).
/// @param covariance Run covariance step: "true"/"false", or "" to keep the
///   model file's [fit_options] value
/// @param verbose Print progress: "true"/"false", or "" to keep the model default
/// @param bloq_method BLOQ handling: "drop", "m3", or "" to use the model default
/// @param threads Number of worker threads for the per-subject parallel
///   loops. `< 0`: not given, keep the model file's [fit_options] threads
///   (#505). `0`: the engine default (cores - 1, at least 2 on two or more
///   cores, capped at 8), requested explicitly, so it overrides a pinned
///   file value. `> 0`: pin the count.
/// @param mu_referencing Use mu-referencing for ETA initialisation:
///   "true"/"false", or "" to keep the model default
/// @param sir Run SIR uncertainty estimation as a post-fit step: "true"/"false",
///   or "" to keep the model default.
///   Tuning knobs (`sir_samples`, `sir_resamples`, `sir_seed`) still flow
///   through `settings`; only the on/off toggle is top-level.
/// @param settings_keys Parallel vector of setting names (pre-stringified).
///   Used together with `settings_values` to pass generic estimation-method
///   options (e.g. `n_exploration`, `sir_samples`, `optimizer`,
///   `inner_maxiter`, `inner_tol`, `steihaug_max_iters`) without needing a
///   new R-Rust argument per option. Keys that duplicate a dedicated
///   argument are rejected so there is a single source of truth. Unknown
///   keys and malformed values also raise an error.
/// @param settings_values Parallel vector of setting values as strings;
///   the Rust side parses each value according to the key's expected type.
/// @return Named list with fit results
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_fit(
    model_path: &str,
    data_path: &str,
    method: Vec<String>,
    covariance: &str,
    verbose: &str,
    bloq_method: &str,
    threads: i32,
    mu_referencing: &str,
    sir: &str,
    gradient: &str,
    settings_keys: Vec<String>,
    settings_values: Vec<String>,
) -> List {
    entry(move || {
        // One read of the model file (core's `ModelSource`, #1752): the parse,
        // the level/covariate bind below and the `model_hash` / `model_text`
        // stamped on the result all describe these bytes, so an edit to the
        // file while the fit runs reaches none of them, and `ferx_save_fit()`
        // bundles exactly what was fitted (ferx-r #577).
        let ferx_core::ModelSource {
            text: model_text,
            hash: model_hash,
            parsed,
            ..
        } = ferx_core::ModelSource::read(Path::new(model_path))
            .map_err(|e| format!("Error parsing model: {e}"))?;
        let mut parsed = parsed;

        // Build fit options
        let mut opts = parsed.fit_options.clone();

        // Apply generic `settings` list before the dedicated args below — the
        // dedicated args are the single source of truth for their keys and always
        // win. Reserved keys (those with a dedicated R argument) are rejected so
        // the precedence rule is explicit rather than silently clobbered.
        //
        // Data-selection keys (`ignore`, `accept`, `ignore_subjects`) are NOT
        // reserved — they flow through `apply_fit_option` which populates
        // opts.ignore_exprs / opts.accept_exprs / opts.ignore_subjects. Data
        // reading happens AFTER this loop so the SelectionFilter sees the merged
        // model-file + R-call conditions.
        if settings_keys.len() != settings_values.len() {
            return Err(argument_refusal(format!(
                "Error: settings keys/values length mismatch ({} vs {})",
                settings_keys.len(),
                settings_values.len()
            )));
        }
        // Reserved keys: these have dedicated ferx_fit() arguments. Keeping them
        // out of `settings` means there is one source of truth per value.
        // NOTE: `optimizer`, `inner_maxiter`, `inner_tol`, and
        // `steihaug_max_iters` intentionally flow through `settings` — they
        // were previously candidates for dedicated args but are fit-method
        // tuning knobs that belong alongside `n_exploration`, `sir_samples`,
        // etc.
        const RESERVED: &[&str] = &[
            "method",
            "covariance",
            "verbose",
            "bloq_method",
            "bloq",
            "threads",
            "mu_referencing",
            "sir",
            "gradient",
            "gradient_method",
        ];
        for (k, v) in settings_keys.iter().zip(settings_values.iter()) {
            let key = k.trim();
            if RESERVED
                .iter()
                .any(|r| r.eq_ignore_ascii_case(key))
            {
                return Err(argument_refusal(format!(
                    "Error: setting `{key}` conflicts with a dedicated ferx_fit() argument — pass it via that argument instead"
                )));
            }
            match ferx_core::parser::model_parser::apply_fit_option(&mut opts, key, v) {
                Ok(true) => {}
                Ok(false) => {
                    return Err(argument_refusal(format!("Error: unknown fit setting `{key}`")))
                }
                Err(e) => return Err(argument_refusal(format!("Error: {e}"))),
            }
        }

        // Read data through the engine's reader settings, which handle
        // [covariates] validation, [data_selection] filters and TTE endpoint
        // routing in one call. The settings are the model file's with the
        // call-time overrides (`ignore =`, `accept =`, `ignore_ids =`,
        // `settings = list(iov_column = ...)`) merged in, and the fit records
        // exactly these, so `ferx_covariance(fit)` / `ferx_sir(fit)` /
        // `ferx_calc_npde(fit)` re-read the fit's own rows (ferx-r #462).
        let mut reader_settings = ferx_core::api::ReaderSettings::from_parsed(&parsed);
        reader_settings.iov_column = opts.iov_column.clone();
        reader_settings.ignore_exprs = opts.ignore_exprs.clone();
        reader_settings.accept_exprs = opts.accept_exprs.clone();
        reader_settings.ignore_subjects = opts.ignore_subjects.clone();
        // One read of the data file, as for the model above (ferx-r #585): the
        // population is parsed from these bytes and `data_hash` names them, so
        // an edit to the file while the fit runs cannot leave the fit recording
        // a hash of rows it never read. Core's reader takes only a path, so the
        // bytes are parsed from a private copy (`StagedData`) rather than from
        // `data_path` a second time, until core reads bytes (ferx-core #2140).
        let data_bytes = std::fs::read(data_path)
            .map_err(|e| format!("Error reading data: cannot read `{data_path}`: {e}"))?;
        let data_hash = ferx_core::io::hash::sha256_bytes(&data_bytes);
        let staged = StagedData::write(&data_bytes)
            .map_err(|e| format!("Error reading data: {e}"))?;
        drop(data_bytes);
        let (mut population, covariate_table) =
            match ferx_core::api::read_population_with(&parsed.model, &reader_settings, staged.path()) {
                Ok(result) => result,
                Err(e) => return Err(engine_refusal("Error reading data: ", e)),
            };
        drop(staged);

        // Bind `theta NAME[COL, ...]` level blocks against the data just read
        // (ferx-r #370): the level count, and so the theta layout, is a property
        // of the (selected) dataset. The bind re-parses `parsed.model`, so it has
        // to come before every stamp on the model below - a stamp made earlier is
        // silently lost. No-op without a re-parse for a model with no level block.
        bind_design_text(&mut parsed, &model_text, &mut population)
            .map_err(|e| e.refusal(""))?;

        // Re-apply the (now settings-merged) ODE solver tolerances onto the model's
        // OdeSpec so call-time `ode_reltol` / `ode_abstol` / `ode_max_steps`
        // overrides take effect. The parser already baked the [fit_options] values;
        // this lets a `ferx_fit(settings = ...)` override win. No-op for analytical
        // models. After the level bind, which would otherwise drop it.
        parsed.model.sync_ode_solver_opts(&opts);

        // An empty `method` vector means the R caller did not pass `method=` — keep
        // whatever the model file's [fit_options] selected (already in `opts` from
        // `parsed.fit_options`). Only an explicit R-side method overrides it, so a
        // model-file `method = saem` is no longer clobbered by R's default (#558).
        if !method.is_empty() {
            // Each token is checked on its own first, so a single R element can
            // never split into two stages once the chain is joined below.
            for m in &method {
                if m.contains([',', '[', ']']) {
                    return Err(argument_refusal(format!(
                        "`method`: `{}` is not one method token - pass a chain as a character vector",
                        m.trim()
                    )));
                }
                method_from_token(m).map_err(argument_refusal)?;
            }
            // The call's method takes the place of the model file's `method =`
            // line, so it is applied as that line would be (ferx-core's
            // `apply_method_option`): stage tokens, `opts.method` / `methods`, and
            // the `interaction` rule - a final `focei` sets it, a final `foce`
            // clears it, any other final stage keeps it. "Keeps" means the
            // default, not what the file's own (replaced) method line left:
            // `interaction` is set by nothing but a method line. So
            // `ferx_fit(method = "vi")` and `[fit_options] method = vi` fit and
            // report the same objective (ferx-r #506).
            opts.interaction = ferx_core::FitOptions::default().interaction;
            let value = if method.len() == 1 {
                method[0].clone()
            } else {
                format!("[{}]", method.join(", "))
            };
            ferx_core::parser::model_parser::apply_method_option(&mut opts, &value)
                .map_err(|e| argument_refusal(format!("`method`: {e}")))?;
            // Recorded once, whether or not the model file also set it; core's
            // method_default_warning keys off it.
            let mut seen = false;
            opts.user_set_keys.retain(|k| k != "method" || !std::mem::replace(&mut seen, true));
        }
        // Boolean fit options forwarded from R as sentinel strings: "" keeps the
        // model file's [fit_options] value (already in `opts` from
        // `parsed.fit_options`), "true"/"false" override it. This prevents an
        // accepted R-side default from silently overruling the model file (#558).
        let apply_flag = |slot: &mut bool, raw: &str, name: &str| {
            // The only caller (`.flag_arg` in fit.R) emits exactly "", "true", or
            // "false"; the catch-all guards against a malformed value rather than
            // accepting tokens the R side never sends.
            match raw.trim().to_lowercase().as_str() {
                "" => {}
                "true" => *slot = true,
                "false" => *slot = false,
                other => {
                    rprintln!(
                        "Unknown {name} value '{}' - expected TRUE or FALSE (keeping model default)",
                        other
                    );
                }
            }
        };
        apply_flag(&mut opts.run_covariance_step, covariance, "covariance");
        apply_flag(&mut opts.verbose, verbose, "verbose");
        apply_flag(&mut opts.mu_referencing, mu_referencing, "mu_referencing");
        apply_flag(&mut opts.sir, sir, "sir");
        // threads < 0: R passed NULL, keep the model file's `threads` (#505).
        // threads == 0: the engine default, named explicitly - it overrides a
        // pinned file value (ferx-core #1416). threads > 0: pin.
        if threads >= 0 {
            opts.threads = (threads > 0).then_some(threads as usize);
        }

        // Optional R-side override for BLOQ handling. Empty string → keep whatever
        // the model file specified. No copy onto `parsed.model.bloq_method`: since
        // ferx-core #1824, `fit()` resolves `opts.bloq_method` itself, per call.
        match bloq_method.trim().to_lowercase().as_str() {
            "" => {}
            "m3" => opts.bloq_method = Some(BloqMethod::M3),
            "drop" | "none" | "ignore" => opts.bloq_method = Some(BloqMethod::Drop),
            other => {
                rprintln!(
                    "Unknown bloq_method '{}' — expected 'm3' or 'drop' (falling back to model default)",
                    other
                );
            }
        }

        // Gradient method override. Empty string → keep the model file's value
        // (#558) instead of forcing Auto; an explicit token overrides it.
        match gradient.trim().to_lowercase().as_str() {
            "" => {}
            "auto" => opts.gradient_method = ferx_core::GradientMethod::Auto,
            "ad" | "autodiff" => opts.gradient_method = ferx_core::GradientMethod::Ad,
            "fd" | "finite" | "finite_difference" => {
                opts.gradient_method = ferx_core::GradientMethod::Fd
            }
            other => {
                rprintln!(
                    "Unknown gradient method '{}' — expected 'auto', 'ad', or 'fd' (falling back to auto)",
                    other
                );
                opts.gradient_method = ferx_core::GradientMethod::Auto;
            }
        }
        // No copy onto `parsed.model.gradient_method`: since ferx-core #1613, `fit()`
        // applies `opts.gradient_method` itself. The parser puts a file's `gradient = fd`
        // in `fit_options` only, so the model's own flag stays `Auto` and an "auto" here
        // reaches the fit unopposed.

        // `settings = list(ode_method = "linear")` on a model that cannot take the
        // exact linear path (ferx-core #2021). `fit()` refuses it as
        // `E_ODE_METHOD_LINEAR` but returns only the text, so raise core's own
        // diagnostic here to keep the code on the R condition. From the model
        // file the parser refuses it instead (`E_PARSE`).
        if opts.ode_method == ferx_core::ode::OdeMethod::Linear {
            let refusal: Vec<ferx_core::Diagnostic> =
                ferx_core::check_model_options(&parsed.model, &opts)
                    .into_iter()
                    .filter(|d| d.code == "E_ODE_METHOD_LINEAR")
                    .collect();
            ferx_core::diagnostics::first_error(&refusal)
                .map_err(|e| engine_refusal("Fit error: ", e))?;
        }

        // Install a cancellation token so Ctrl-C on the R console aborts the fit.
        let cancel = CancelFlag::new();
        opts.cancel = Some(cancel.clone());

        // Build initial parameters (initial values now live in [parameters] block)
        let init_params = parsed.model.default_params.clone();

        // Run the fit on a worker thread and poll for R interrupts on the main
        // thread. Scoped threads let us borrow `parsed.model` and `population`
        // without cloning them. The worker exits cooperatively when `cancel` is
        // set — there is a small (poll-interval bounded) tail where the worker
        // drains its last iteration before returning Err("cancelled by user").
        //
        // The worker signals completion on a channel so the main thread wakes the
        // instant the fit finishes. `POLL_MS` therefore bounds only interrupt
        // latency, not the wall time of a fast fit — a previous `is_finished()` +
        // `sleep(POLL_MS)` loop imposed a ~POLL_MS floor on every call, which
        // dominated short fits (e.g. fixed-parameter MAP, where the fit is sub-ms).
        let result = std::thread::scope(|s| {
            let (done_tx, done_rx) = std::sync::mpsc::channel::<()>();
            // Bind borrows explicitly so the `move` closure captures these Copy
            // references (and `done_tx` by value) rather than moving `parsed` /
            // `population`, which are still needed after the fit returns.
            let model_ref = &parsed.model;
            let pop_ref = &population;
            let init_ref = &init_params;
            let opts_ref = &opts;
            let handle = s.spawn(move || {
                let r = ferx_core::fit(model_ref, pop_ref, init_ref, opts_ref);
                // Ignore send errors: the receiver is only dropped once we stop
                // waiting, which happens after the worker has already finished.
                let _ = done_tx.send(());
                r
            });

            loop {
                match done_rx.recv_timeout(std::time::Duration::from_millis(POLL_MS)) {
                    // Worker finished (or its sender was dropped on panic) — join
                    // below collects the real result / propagates the panic.
                    Ok(()) | Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => break,
                    Err(std::sync::mpsc::RecvTimeoutError::Timeout) => {
                        // Still running: service R interrupts, then keep waiting
                        // for the worker to drain and report (cancelled or not).
                        if pending_interrupt() {
                            cancel.cancel();
                        }
                    }
                }
            }

            handle.join()
        });

        // A cancel or a worker panic raises a proper R error, recorded as
        // such, rather than a silent empty-list return (#521).
        let mut result = fit_outcome(result, cancel.is_cancelled(), |e| {
            engine_refusal("Fit error: ", e)
        })?;

        // Record source-file provenance on the result so `ferx_sir(fit)` can
        // refuse to run against a tampered model or dataset later. We compute
        // the hashes here (not inside ferx_core::fit) because the R binding
        // owns the path strings the user supplied. Hashing failures are
        // non-fatal — the fit already succeeded, and missing hashes just mean
        // `ferx_sir` will fall back to a no-verification call.
        result.model_path = Some(model_path.to_string());
        result.data_path = Some(data_path.to_string());
        //
        // `data_hash` is the hash of the bytes the population was read from
        // (above), not of the file as it is now (ferx-r #585).
        //
        // `model_hash` and `model_text` are the one read the fit was parsed
        // and bound from (above), so the text is exactly the bytes the hash
        // names (CRLF, BOM and a missing trailing newline included).
        // The bundle's `model.ferx` is that text, rather than a re-read of a
        // file that may have been edited since (ferx-r #577).
        result.model_hash = Some(model_hash);
        result.data_hash = Some(data_hash);
        result.model_text = Some(model_text);
        // Attach the covariate table built during the strict read above (None when
        // the model has no `[covariates]` block). `fit()` itself leaves this None.
        result.covariate_table = covariate_table;
        // `fit()` stamps the population fingerprint but not the settings the
        // population was read with; record those so a post-hoc step re-reads
        // the same rows (ferx-r #462), as `fit_from_files` does.
        result.reader_settings = Some(reader_settings);

        // Convert to R list
        let model_text = result.model_text.clone().unwrap_or_default();
        fit_result_to_list(&result, &population, &parsed.model, &parsed.bindings, &model_text)
    })
}

/// Simulate from a NLME model.
///
/// @param model_path Path to .ferx model file
/// @param data_path Path to NONMEM-format CSV (for population structure)
/// @param n_sim Number of simulations
/// @param seed Random seed
/// @param match_method Propensity-score matching method: "none" (off),
///   "optimal", "nearest", or "rank" (requires observed DV)
/// @param etas `NULL` to draw every subject's random effects, or the supplied
///   ones `ferx_simulate(etas =, kappas =)` packed (ferx-r #836); see
///   `supplied_sim_etas`.
/// @param run_args `NULL` when `model_path` is a model file, which `n_sim`, `seed` and
///   `data_path` then steer. For a run spec (`.ferxsim`, ferx-core #948), the arguments
///   that win over it (`run_arguments_from_r`); those three are then unused.
/// @return Data frame with DRAW, SIM, ID, TIME, CMT, IPRED, DV_SIM, OBSERVED
///   columns. DV_SIM carries the simulated 0/1 outcome for a `[binary_model]`
///   endpoint row; OBSERVED is set only for TTE rows (NA otherwise). A
///   `[mixture]` model adds a trailing integer MIXNUM column (ferx-core #2372).
/// @export
#[extendr]
fn ferx_rust_simulate(
    model_path: &str,
    data_path: &str,
    n_sim: i32,
    seed: i32,
    match_method: &str,
    horizon: f64,
    etas: Robj,
    run_args: Robj,
) -> Robj {
    entry(move || {
        let match_method = match parse_match_method(match_method) {
            Ok(m) => m,
            Err(e) => return Err(e),
        };
        // parse_full_model_file (vs parse_model_file) so iov_column is available
        // for the reader; without it, models with kappa declarations panic in
        // pk_param_fn (Eta index >= n_bsv_eta).
        // A run spec (ferx-core #948) states its own options and dataset, and is bound on the
        // text of both files.
        let (mut parsed, spec_text, run) = if run_args.is_null() {
            let parsed = ferx_core::parse_full_model_file(Path::new(model_path))
                .map_err(|e| format!("Error parsing model: {e}"))?;
            (parsed, None, None)
        } else {
            let args = run_arguments_from_r(&run_args)?;
            let mut spec = ferx_core::RunSpec::load(model_path).map_err(|e| engine_refusal("", e))?;
            let run = spec.resolve_static(&args).map_err(|e| engine_refusal("", e))?;
            (spec.parsed, Some(spec.text), Some(run))
        };
        let data_path = match &run {
            Some(run) => run_data_path(run)?,
            None => data_path,
        };

        // Simulation reads a missing `DV` as a design point, not as a forgotten
        // `MDV=1` (ferx-core #957): here the DV is the column being produced, so
        // `DV = .` at a sampling time means "simulate here". `MDV=1` still excludes
        // the record, and fitting keeps the skip. Without a fit, the records are
        // the ones the model file's `[data_selection]` keeps (ferx-r #905).
        let selection = model_file_selection(&parsed)?;
        let mut population = read_design_population(&parsed, data_path, selection.as_ref())?;

        // A level block's theta layout comes from this design: the model's own
        // initial values drive it, so the design's levels are the right ones
        // (ferx-r #370). No-op for a model with no level block.
        match &spec_text {
            Some(text) => bind_design_text(&mut parsed, text, &mut population),
            None => bind_design(&mut parsed, model_path, &mut population),
        }
        .map_err(|e| e.refusal(""))?;
        let (mut n_sim, mut seed) = (n_sim as usize, seed as u64);
        if let Some(run) = &run {
            run.apply_solver(&mut parsed.model, &parsed.fit_options)
                .map_err(|e| engine_refusal("", e))?;
            // Resolved: both are stated.
            n_sim = run.options.n_sim.unwrap_or(n_sim);
            seed = run.options.seed.unwrap_or(seed);
        }
        // The occasions a model-file `iov_occasion` rule derives (ferx-r #523):
        // the reader fills them from `iov_column` only.
        let occasion_notes = derive_file_occasions(&parsed, &mut population);

        let opts = ferx_core::SimulateOptions {
            seed: Some(seed),
            match_method,
            // TTE administrative horizon for ODE-accumulated (joint PK-TTE) endpoints
            // (ferx-core #522/#564). A finite, positive value enables drug-driven
            // event-time sampling; a non-finite / non-positive value (the R wrapper's
            // `horizon = NULL` sentinel) means "unset", i.e. Gaussian-only as before.
            horizon: (horizon.is_finite() && horizon > 0.0).then_some(horizon),
            ..Default::default()
        };
        // `etas =` without a fit: a table, at the model's initial parameters
        // (ferx-r #836). The occasions are the ones derived above.
        let supplied = supplied_sim_etas("ferx_simulate", &parsed.model, &etas)?;
        let params = &parsed.model.default_params;
        let mut output = match &supplied {
            None => ferx_core::simulate_with_options_diag(
                &parsed.model, &population, params, n_sim, &opts,
            ),
            Some(etas) => ferx_core::simulate_at_etas_diag(
                &parsed.model, &population, params, etas, n_sim, &opts,
            ),
        }
        .map_err(|e| engine_refusal("Error simulating: ", e))?;
        note_nothing_simulated(&mut output, &population);
        if let Some(run) = &run {
            output.warnings.extend(run.warnings.iter().cloned());
        }

        // `output.warnings` already carries the data reader's findings: ferx-core
        // #1410 folds `population.warnings` into it (minus the ones the model
        // makes moot), so relaying `population.warnings` too would say each twice.
        let table = attach_sim_warnings(
            attach_sim_parameters(sim_results_to_df(&output.results), &output, &parsed.model),
            occasion_notes,
            &output,
        );
        Ok(attach_run_record(table, run.as_ref().map(|r| &r.record)))
    })
}

/// Simulate using fitted parameters.
///
/// @param model_path Path to .ferx model file (used for structure + default metadata)
/// @param data_path Path to NONMEM-format CSV (for population structure)
/// @param theta Fitted theta vector
/// @param omega_flat Row-major flattened omega matrix
/// @param omega_dim Side length of the omega matrix
/// @param sigma Fitted sigma vector
/// @param omega_iov_flat Row-major flattened fitted IOV (kappa) omega matrix;
///   empty when the model declares no `kappa`.
/// @param omega_iov_dim Side length of the IOV omega matrix; 0 when no IOV.
/// @param mixture_overrides `fit$mixture_overrides`, a `[mixture]` fit's
///   fitted per-class Omega/Sigma override values (ferx-core #1765); empty
///   when the fit carries none. Each class is rebuilt from the fitted base
///   Omega/Sigma plus these (ferx-r #672).
/// @param packed_estimate `fit$packed_estimate`, the optimizer's packed
///   estimate (empty when the fit carries none). Read only for a `[mixture]`
///   fit that records no `mixture_overrides`, whose override values it holds
///   (ferx-core #1765; ferx-r #675).
/// @param fit_reading How `data_path` is read (ferx-r #793), from
///   `.ferx_fit_reading()`: every record (`fit_rows` FALSE, `selection =
///   "all"`), or as the fit read it (`selection = "fit"`; see
///   `read_fit_population`).
/// @param iov_occasion `fit$iov_occasion`, the IOV occasion rule the fit ran
///   with (ferx-r #523): the population's occasions are derived with it, as
///   the fit derived them. "" when the fit records none.
/// @param n_sim Number of simulations
/// @param seed Random seed
/// @param match_method Propensity-score matching method: "none" (off),
///   "optimal", "nearest", or "rank" (requires observed DV)
/// @param etas `NULL` to draw every subject's random effects, or the supplied
///   ones `ferx_simulate(etas =, kappas =)` packed (ferx-r #836); see
///   `supplied_sim_etas`.
/// @return Data frame with DRAW, SIM, ID, TIME, CMT, IPRED, DV_SIM, OBSERVED
///   columns. DV_SIM carries the simulated 0/1 outcome for a `[binary_model]`
///   endpoint row; OBSERVED is set only for TTE rows (NA otherwise). A
///   `[mixture]` model adds a trailing integer MIXNUM column (ferx-core #2372).
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_simulate_from_fit(
    model_path: &str,
    data_path: &str,
    theta: Vec<f64>,
    omega_flat: Vec<f64>,
    omega_dim: i32,
    sigma: Vec<f64>,
    omega_iov_flat: Vec<f64>,
    omega_iov_dim: i32,
    residual_rho: Vec<f64>,
    residual_rho_pairs: Vec<i32>,
    mixture_overrides: Vec<f64>,
    packed_estimate: Vec<f64>,
    fit_bindings: List,
    fit_reading: List,
    iov_occasion: &str,
    n_sim: i32,
    seed: i32,
    match_method: &str,
    horizon: f64,
    etas: Robj,
) -> Robj {
    entry(move || {
        let match_method = match parse_match_method(match_method) {
            Ok(m) => m,
            Err(e) => return Err(e),
        };
        let mut parsed = match ferx_core::parse_full_model_file(Path::new(model_path)) {
            Ok(p) => p,
            Err(e) => return Err(format!("Error parsing model: {e}")),
        };

        // Every record in `data` as a design (a `DV = .` sampling row is
        // simulated, ferx-core #957), or the fit's own records and missing-DV
        // skip under `selection = "fit"` (ferx-r #793); either way placed on the
        // fit's theta layout (ferx-r #370).
        let reading = fit_reading_from_r(&fit_reading)?;
        let fitted = fit_bindings_from_r(&fit_bindings)?;
        let (mut population, fingerprint_notes) = read_population_from_fit(
            "ferx_simulate",
            &mut parsed,
            model_path,
            data_path,
            &reading,
            &fitted,
            read_design_population,
            true,
        )?;
        // The occasions the fit derived, under its own rule (ferx-r #523); see
        // `derive_fit_occasions_with_rule`.
        let (occasion_notes, rule) =
            derive_fit_occasions_with_rule("ferx_simulate", &parsed, &mut population, iov_occasion)?;
        let occasion_notes = occasion_notes.after_fingerprint(fingerprint_notes);
        let supplied = supplied_sim_etas("ferx_simulate", &parsed.model, &etas)?;

        let params = match params_from_fit(
            &parsed.model,
            &theta,
            &omega_flat,
            omega_dim,
            &sigma,
            &omega_iov_flat,
            omega_iov_dim,
            &residual_rho,
            &residual_rho_pairs,
            &mixture_overrides,
            &packed_estimate,
            MixtureClasses::Read,
        ) {
            Ok(p) => p,
            Err(e) => return Err(e),
        };

        let opts = ferx_core::SimulateOptions {
            seed: Some(seed as u64),
            match_method,
            // TTE administrative horizon (ferx-core #522/#564); see `ferx_rust_simulate`.
            horizon: (horizon.is_finite() && horizon > 0.0).then_some(horizon),
            // At supplied random effects, the rule the occasions were derived
            // under, which core checks against a fit's kappa-hat labels (ferx-r
            // #836). The drawn path keeps the labels derived above, as before.
            iov_occasion: if supplied.is_some() { rule } else { None },
            ..Default::default()
        };
        let mut output = match &supplied {
            None => ferx_core::simulate_with_options_diag(
                &parsed.model, &population, &params, n_sim as usize, &opts,
            ),
            Some(etas) => ferx_core::simulate_at_etas_diag(
                &parsed.model, &population, &params, etas, n_sim as usize, &opts,
            ),
        }
        .map_err(|e| engine_refusal("Error simulating: ", e))?;
        note_nothing_simulated(&mut output, &population);
        // Reader findings are already in `output.warnings`; see `ferx_rust_simulate`.
        Ok(attach_sim_warnings(
            attach_sim_parameters(sim_results_to_df(&output.results), &output, &parsed.model),
            occasion_notes,
            &output,
        ))
    })
}

/// Simulate state-reactive ("adaptive" / feedback) dosing from a model's
/// `[adaptive_dosing]` block.
///
/// A declarative controller in the model file's `[adaptive_dosing]` block
/// reads the simulated (optionally assay-noised) state at each decision time and
/// titrates the next dose. The data may carry a **pre-scheduled base regimen**
/// (ordinary `EVID=1/4` dose rows - a loading / maintenance dose); the controller
/// then augments it. A dose-free base subject (observation grid only) is equally
/// valid. Base doses are honored in the trajectories and the `auc_target` metric
/// but are **not** written to the dose ledger, which holds controller doses only.
///
/// @param model_path Path to .ferx model file containing an `[adaptive_dosing]` block
/// @param run_args The run options, dataset and reference arm the caller named, which win
///   over the file's own (ferx-core #948); see `run_arguments_from_r`.
/// @param supply_etas `FALSE` draws every subject's eta from Omega; `TRUE`
///   simulates each subject with a row of `eta_ids` / `eta_names` / `eta_flat`
///   at those etas (ferx-core #1594).
/// @param eta_ids Subject IDs of the supplied etas, verbatim; ignored unless
///   `supply_etas`.
/// @param eta_names The eta names, which the engine checks against the model's
///   (names and order).
/// @param eta_flat Row-major `length(eta_ids)` x `length(eta_names)` etas.
/// @param unmatched "refuse" or "draw": what to do with a data subject that has
///   no row in the supplied etas.
/// @param run_options List of `probs` (the three summary quantile probabilities),
///   `threshold_metric` / `threshold_value` / `threshold_analyte` /
///   `threshold_decision` (the summary's `FractionAtLeast` thresholds) and
///   `decompose` (also run the variance decomposition).
/// @return Named list of four data frames: `trajectories` (DRAW, SIM, ID, TIME,
///   CMT, IPRED, DV_SIM, OBSERVED), `doses` (the realized dose ledger), `decisions` (one row
///   per decision, including holds), and `metrics` (one row per realized run —
///   the per-subject outcome summary: cumulative dose, dose-change counts, holds,
///   discontinuation, observed-signal summary, `% time in window` when the
///   model declares a `target_window`, and whether the run's eta was supplied)
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_simulate_adaptive(
    model_path: &str,
    run_args: Robj,
    supply_etas: bool,
    eta_ids: Vec<String>,
    eta_names: Vec<String>,
    eta_flat: Vec<f64>,
    unmatched: &str,
    run_options: List,
) -> Robj {
    entry(move || {
        let etas = AdaptiveEtas::from_r(supply_etas, eta_ids, eta_names, eta_flat, unmatched)?;
        let extras = AdaptiveRunExtras::from_r(&run_options)?;
        simulate_adaptive(model_path, &run_args, None, etas, extras)
    })
}

/// Simulate state-reactive dosing at a fit's estimates.
///
/// [`ferx_rust_simulate_adaptive`] at the fitted parameters rather than the
/// model file's initial values (ferx-core #1594), as `ferx_rust_simulate_from_fit`
/// is `ferx_rust_simulate` at them: the design is placed on the fit's theta
/// layout before the fitted theta is read by position. It takes no
/// `iov_occasion`: the adaptive engine keys kappa by decision window, not by
/// the data's occasions.
///
/// @param model_path Path to .ferx model file containing an `[adaptive_dosing]` block
/// @param theta Fitted theta vector
/// @param omega_flat Row-major flattened omega matrix
/// @param omega_dim Side length of the omega matrix
/// @param sigma Fitted sigma vector
/// @param omega_iov_flat Row-major flattened fitted IOV (kappa) omega matrix;
///   empty when the model declares no `kappa`.
/// @param omega_iov_dim Side length of the IOV omega matrix; 0 when no IOV.
/// @param mixture_overrides `fit$mixture_overrides`, a `[mixture]` fit's
///   fitted per-class Omega/Sigma override values (ferx-core #1765); empty
///   when the fit carries none. Each class is rebuilt from the fitted base
///   Omega/Sigma plus these (ferx-r #672).
/// @param packed_estimate `fit$packed_estimate`, the optimizer's packed
///   estimate (empty when the fit carries none). Read only for a `[mixture]`
///   fit that records no `mixture_overrides`, whose override values it holds
///   (ferx-core #1765; ferx-r #675).
/// @param residual_rho Fitted `block_sigma` residual correlations (empty when
///   the model declares none), one per row of `fit$residual_correlations`
/// @param residual_rho_pairs The 1-based `(sigma_i, sigma_j)` pair of each
///   entry of `residual_rho`, flattened `i1, j1, i2, j2, ...`; matched against
///   the model's declared pairs, so the row order does not matter
/// @param fit_bindings The fit's data-derived bindings (theta level layout,
///   covariate statistics).
/// @param scoring_settings `fit$scoring_settings`, whose ODE settings the run
///   integrates at (ferx-r #853); `NULL` for a fit that records none.
/// @param run_args The run options, dataset and reference arm the caller named, which win
///   over the file's own (ferx-core #948); see `run_arguments_from_r`.
/// @param supply_etas,eta_ids,eta_names,eta_flat,unmatched Supplied
///   per-subject etas, as in `ferx_rust_simulate_adaptive`
/// @param uncertainty_method `""` simulates at the fit's estimates; `"asymptotic"`
///   or `"sir"` propagates the fit's parameter uncertainty (ferx-core #946),
///   drawing `n_draws` parameter sets from the fit's covariance matrix or its
///   kept SIR resamples
/// @param cov_matrix_flat,cov_matrix_dim,sir_resamples_flat,sir_resamples_n,sir_resamples_dim
///   The fit's uncertainty payload, as in `ferx_rust_simulate_with_uncertainty`;
///   ignored when `uncertainty_method` is `""`
/// @param n_draws Number of parameter draws; ignored without uncertainty
/// @param run_options As in `ferx_rust_simulate_adaptive`
/// @return The list `ferx_rust_simulate_adaptive` returns; `parameters` holds
///   one row per draw under uncertainty.
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_simulate_adaptive_from_fit(
    model_path: &str,
    theta: Vec<f64>,
    omega_flat: Vec<f64>,
    omega_dim: i32,
    sigma: Vec<f64>,
    omega_iov_flat: Vec<f64>,
    omega_iov_dim: i32,
    residual_rho: Vec<f64>,
    residual_rho_pairs: Vec<i32>,
    mixture_overrides: Vec<f64>,
    packed_estimate: Vec<f64>,
    fit_bindings: List,
    scoring_settings: Robj,
    run_args: Robj,
    supply_etas: bool,
    eta_ids: Vec<String>,
    eta_names: Vec<String>,
    eta_flat: Vec<f64>,
    unmatched: &str,
    uncertainty_method: &str,
    cov_matrix_flat: Vec<f64>,
    cov_matrix_dim: i32,
    sir_resamples_flat: Vec<f64>,
    sir_resamples_n: i32,
    sir_resamples_dim: i32,
    n_draws: i32,
    run_options: List,
) -> Robj {
    entry(move || {
        let etas = AdaptiveEtas::from_r(supply_etas, eta_ids, eta_names, eta_flat, unmatched)?;
        let extras = AdaptiveRunExtras::from_r(&run_options)?;
        let uncertainty = if uncertainty_method.is_empty() {
            None
        } else {
            let unc = FitUncertainty {
                method: uncertainty_method_from_r(uncertainty_method)
                    .map_err(|e| format!("ferx_simulate_adaptive: {e}"))?,
                cov_matrix_flat: &cov_matrix_flat,
                cov_matrix_dim,
                sir_resamples_flat: &sir_resamples_flat,
                sir_resamples_n,
                sir_resamples_dim,
            };
            // R refuses `n_draws < 1`; a negative count reaching here is clamped
            // to 0, which the engine refuses (`E_ADAPTIVE_OPTIONS`), never wrapped.
            Some((unc, n_draws.max(0) as usize))
        };
        let fit = AdaptiveFit {
            theta: &theta,
            omega_flat: &omega_flat,
            omega_dim,
            sigma: &sigma,
            omega_iov_flat: &omega_iov_flat,
            omega_iov_dim,
            residual_rho: &residual_rho,
            residual_rho_pairs: &residual_rho_pairs,
            mixture_overrides: &mixture_overrides,
            packed_estimate: &packed_estimate,
            fitted: fit_bindings_from_r(&fit_bindings)?,
            fit_bindings: &fit_bindings,
            scoring: scoring_settings_from_r(
                "ferx_simulate_adaptive",
                "fit$scoring_settings",
                &scoring_settings,
            )?,
            uncertainty,
        };
        simulate_adaptive(model_path, &run_args, Some(fit), etas, extras)
    })
}

/// Each known subject's own etas for an adaptive run (ferx-core #1594), as the
/// R side flattened `etas =`, and the policy for a data subject without a row.
struct AdaptiveEtas {
    etas: ferx_core::SuppliedEtas,
    unmatched: ferx_core::UnmatchedSubjects,
}

impl AdaptiveEtas {
    /// `None` when `supply_etas` is `FALSE`: every subject's eta is drawn. The
    /// table checks (row shape, finite values, a repeated ID) are
    /// `SuppliedEtas::from_table`'s; the name check and the unmatched-subject
    /// refusal come later, from the run itself, so all of them reach R coded
    /// `E_SUPPLIED_ETAS`.
    fn from_r(
        supply_etas: bool,
        eta_ids: Vec<String>,
        eta_names: Vec<String>,
        eta_flat: Vec<f64>,
        unmatched: &str,
    ) -> std::result::Result<Option<Self>, String> {
        if !supply_etas {
            return Ok(None);
        }
        let unmatched = match unmatched {
            "refuse" => ferx_core::UnmatchedSubjects::Refuse,
            "draw" => ferx_core::UnmatchedSubjects::Draw,
            other => {
                return Err(format!(
                    "ferx_simulate_adaptive: `unmatched` must be \"refuse\" or \"draw\", not \"{other}\""
                ))
            }
        };
        let rows = table_rows(&eta_flat, eta_names.len(), eta_ids.len());
        let etas = ferx_core::SuppliedEtas::from_table(eta_ids, eta_names, rows)
            .map_err(|e| engine_refusal("ferx_simulate_adaptive: ", e))?;
        Ok(Some(Self { etas, unmatched }))
    }
}

/// A row-major table flattened by R, as rows of `n_cols`; `n_rows` empty rows when
/// there are no columns.
fn table_rows(flat: &[f64], n_cols: usize, n_rows: usize) -> Vec<Vec<f64>> {
    if n_cols == 0 {
        vec![Vec::new(); n_rows]
    } else {
        flat.chunks(n_cols).map(<[f64]>::to_vec).collect()
    }
}

/// The random effects `ferx_simulate(etas =, kappas =)` supplies (ferx-r #836), as
/// the R side packed them: `NULL` for none (every eta drawn), else a list of
/// `bundle` (a fit's `.fitrx` bytes, or `NULL` for a table), `eta_ids` /
/// `eta_names` / `eta_flat` (the table, row-major), and `kappa_ids` / `kappa_occ` /
/// `kappa_names` / `kappa_flat` (`kappa_ids` empty: no `kappas =`).
///
/// A fit's bytes go through `SuppliedEtas::from_fit`, so its eta-hat and its
/// labelled kappa-hat are the fit's own (a fit's bytes are the fit, ferx-r #712); a
/// table through `from_table`. `kappas =` replaces whatever kappa either carried
/// (`with_kappas`). Every check of the values is core's, coded `E_SUPPLIED_ETAS`.
fn supplied_sim_etas(
    entry_point: &str,
    model: &CompiledModel,
    etas: &Robj,
) -> std::result::Result<Option<ferx_core::SuppliedEtas>, String> {
    if etas.is_null() {
        return Ok(None);
    }
    let list = etas.as_list().ok_or("internal: `etas` is not a list")?;
    let fields: HashMap<&str, Robj> = list.iter().collect();
    let field = |name: &str| -> std::result::Result<&Robj, String> {
        fields.get(name).ok_or_else(|| format!("internal: `etas${name}` is missing"))
    };
    let strings = |name: &str| -> std::result::Result<Vec<String>, String> {
        let v = field(name)?;
        if v.len() == 0 {
            return Ok(Vec::new());
        }
        v.as_string_vector().ok_or_else(|| format!("internal: `etas${name}` is not character"))
    };
    let reals = |name: &str| -> std::result::Result<Vec<f64>, String> {
        let v = field(name)?;
        if v.len() == 0 {
            return Ok(Vec::new());
        }
        v.as_real_vector().ok_or_else(|| format!("internal: `etas${name}` is not numeric"))
    };
    let prefix = format!("{entry_point}: ");
    let bundle = field("bundle")?;
    let supplied = if bundle.is_null() {
        let ids = strings("eta_ids")?;
        let names = strings("eta_names")?;
        let rows = table_rows(&reals("eta_flat")?, names.len(), ids.len());
        ferx_core::SuppliedEtas::from_table(ids, names, rows)
    } else {
        let bytes = bundle.as_raw_slice().ok_or("internal: `etas$bundle` is not raw")?;
        let fit = read_bundle_fit(bytes).map_err(|e| format!("{prefix}{e}"))?.fit;
        ferx_core::SuppliedEtas::from_fit(&fit, model)
    }
    .map_err(|e| engine_refusal(&prefix, e))?;
    let kappa_ids = strings("kappa_ids")?;
    if kappa_ids.is_empty() {
        return Ok(Some(supplied));
    }
    // R refuses an NA or negative label before the call.
    let occasions: Vec<u32> = field("kappa_occ")?
        .as_integer_vector()
        .ok_or("internal: `etas$kappa_occ` is not integer")?
        .into_iter()
        .map(|o| o as u32)
        .collect();
    let names = strings("kappa_names")?;
    let rows = table_rows(&reals("kappa_flat")?, names.len(), kappa_ids.len());
    supplied
        .with_kappas(kappa_ids, occasions, names, rows)
        .map(Some)
        .map_err(|e| engine_refusal(&prefix, e))
}

/// The fit pieces `ferx_rust_simulate_adaptive_from_fit` simulates at.
struct AdaptiveFit<'a> {
    theta: &'a [f64],
    omega_flat: &'a [f64],
    omega_dim: i32,
    sigma: &'a [f64],
    omega_iov_flat: &'a [f64],
    omega_iov_dim: i32,
    residual_rho: &'a [f64],
    residual_rho_pairs: &'a [i32],
    mixture_overrides: &'a [f64],
    packed_estimate: &'a [f64],
    fitted: DataBindings,
    /// The R list `fitted` was read from: the uncertainty draws read what the
    /// fit's covariance step held from it.
    fit_bindings: &'a List,
    /// `fit$scoring_settings`, whose ODE settings the run integrates at
    /// (`sync_fit_ode_solver`, ferx-r #853).
    scoring: Option<ferx_core::ScoringSettings>,
    /// Parameter uncertainty (ferx-core #946): where the draws come from and
    /// how many. `None` simulates at the fit's estimates.
    uncertainty: Option<(FitUncertainty<'a>, usize)>,
}

/// The body of both adaptive entry points: at the model file's initial values
/// when `fit` is `None`, otherwise at the fit's; each subject `etas` carries at
/// its own etas, the rest drawn from Omega.
#[allow(clippy::too_many_arguments)]
fn simulate_adaptive(
    model_path: &str,
    run_args: &Robj,
    fit: Option<AdaptiveFit>,
    etas: Option<AdaptiveEtas>,
    extras: AdaptiveRunExtras,
) -> std::result::Result<Robj, String> {
    let args = run_arguments_from_r(run_args)?;
    let refused = |e| engine_refusal("ferx_simulate_adaptive: ", e);
    let mut spec = ferx_core::RunSpec::load(model_path)
        .map_err(|e| engine_refusal("ferx_simulate_adaptive: error parsing model: ", e))?;
    // The solver settings a run option wins over are the ones the fit ran at (ferx-r #853).
    if let Some(scoring) = fit.as_ref().and_then(|f| f.scoring.as_ref()) {
        spec.parsed.fit_options = scoring.ode_options(&spec.parsed.fit_options);
    }
    // The file's own run options and dataset, and the arguments that win over them
    // (ferx-core #948).
    let mut run = spec.resolve_adaptive(&args).map_err(refused)?;
    // A resolved run states both.
    let (n_sim, n_reps) = (run.options.n_sim.unwrap_or(1), run.options.n_reps.unwrap_or(1));
    // A design the decomposition cannot separate is refused before anything
    // runs, not after the whole simulation (#779 review, finding 5).
    if extras.decompose {
        let n_draws = fit.as_ref().and_then(|f| f.uncertainty.as_ref()).map(|(_, n)| *n);
        check_decomposition_design(n_sim, n_reps, n_draws)?;
    }
    let labels = run.reference.as_ref().map(reference_arm_labels).transpose()?;
    let data_path = run_data_path(&run)?.to_string();
    let data_path = data_path.as_str();
    let ferx_core::RunSpec { mut parsed, text, .. } = spec;
    // The reactive controller is the `[adaptive_dosing]` block, which `resolve_adaptive` has
    // refused a run without. Taken out of `parsed` rather than borrowed, so the level bind
    // below can re-parse the model; the bind replaces `parsed.model` only.
    let policy = parsed.adaptive_dosing.take().ok_or("internal: no `[adaptive_dosing]` policy")?;
    let iov_col = parsed.fit_options.iov_column.clone();
    // Simulation reads a missing `DV` as a design point, not as a forgotten
    // `MDV=1` (ferx-core #957): here the DV is the column being produced, so
    // `DV = .` at a sampling time means "simulate here". `MDV=1` still excludes
    // the record, and fitting keeps the skip. Without a fit, the records are the
    // ones the model file's `[data_selection]` keeps (ferx-r #905); with one,
    // every record in `data`, as the other from-fit steps read by default.
    let selection = match &fit {
        None => model_file_selection(&parsed).map_err(|e| format!("ferx_simulate_adaptive: {e}"))?,
        Some(_) => None,
    };
    let (population, _) = match ferx_core::api::read_population_for_simulation(
        &parsed.model,
        &parsed.covariate_decls,
        data_path,
        None,
        iov_col.as_deref(),
        selection.as_ref(),
        &parsed.column_map,
    ) {
        Ok(r) => r,
        Err(e) => return Err(format!("ferx_simulate_adaptive: error reading data: {e}")),
    };
    let mut population = selected_population(population, selection.as_ref(), false)
        .map_err(|e| prefix_refusal("ferx_simulate_adaptive: ", e))?;

    let mut fit_result: Option<FitResult> = None;
    let (params, occasion_notes) = match &fit {
        None => {
            // A level block's theta layout comes from this design: the model's
            // own initial values drive it, so the design's levels are the right
            // ones (ferx-r #370). No-op for a model with no level block.
            bind_design_text(&mut parsed, &text, &mut population)
                .map_err(|e| e.refusal("ferx_simulate_adaptive: "))?;
            // The occasions a model-file `iov_occasion` rule derives (ferx-r
            // #523): the reader fills them from `iov_column` only.
            let notes = derive_file_occasions(&parsed, &mut population);
            (parsed.model.default_params.clone(), notes)
        }
        Some(f) => {
            // Place the design on the fit's theta layout before anything reads
            // theta by position (ferx-r #370); see `bind_design_from_fit`.
            bind_design_from_fit(&mut parsed, model_path, &mut population, &f.fitted)
                .map_err(|e| e.refusal("ferx_simulate_adaptive: "))?;
            // No `derive_fit_occasions`, unlike the other from-fit paths: the
            // adaptive engine draws kappa per decision window (occasion =
            // decision index, ferx-core `api/adaptive.rs`) and never reads the
            // data's occasion labels. Deriving them changed no output, but it
            // refused a fit that records no rule (ferx-r #598 review).
            let params = params_from_fit(
                &parsed.model,
                f.theta,
                f.omega_flat,
                f.omega_dim,
                f.sigma,
                f.omega_iov_flat,
                f.omega_iov_dim,
                f.residual_rho,
                f.residual_rho_pairs,
                f.mixture_overrides,
                f.packed_estimate,
                MixtureClasses::Read,
            )
            .map_err(|e| prefix_refusal("ferx_simulate_adaptive: ", e))?;
            // The fit the uncertainty draws come from (ferx-core #946), rebuilt
            // from the same values as `params`, on the bound layout, exactly as
            // `ferx_rust_simulate_with_uncertainty` rebuilds it. The engine
            // refuses a `params` that is not this fit's point estimate.
            if let Some((unc, _)) = &f.uncertainty {
                fit_result = Some(
                    build_fit_result_for_uncertainty(
                        &parsed.model,
                        f.theta,
                        f.omega_flat,
                        f.omega_dim,
                        f.sigma,
                        f.omega_iov_flat,
                        f.omega_iov_dim,
                        unc,
                        f.residual_rho,
                        f.residual_rho_pairs,
                        f.mixture_overrides,
                        f.packed_estimate,
                        f.fit_bindings,
                    )
                    .map_err(|e| prefix_refusal("ferx_simulate_adaptive: ", e))?,
                );
            }
            (params, OccasionNotes::none())
        }
    };

    // After the last bind, which builds the model anew. With a fit, `fit_options` holds the
    // settings the fit ran at.
    run.apply_solver(&mut parsed.model, &parsed.fit_options).map_err(refused)?;
    // No file states a fit's solver settings, nor that every record is read.
    if fit.is_some() {
        run.record.resolved_text = None;
    }

    // A failure here (analytical model, an unsupported dosing/covariate
    // combination, or a verify divergence that taints the result) is raised as an
    // R error rather than
    // returned as NULL: the adaptive path has more — and more consequential —
    // failure modes than a plain simulate, and a verify divergence in particular
    // must not be silently missable.
    // Supplied etas (ferx-core #1594): the engine refuses a `[mixture]` model,
    // names that are not the model's in its order, and under "refuse" a data
    // subject with no row, all before any subject runs. A supplied subject still
    // consumes its draw from the eta stream, so every drawn subject gets the eta
    // the same seed gives without supplied etas.
    let mut inputs = ferx_core::AdaptiveInputs::new(&params);
    if let Some(e) = &etas {
        inputs = inputs.with_etas(&e.etas).with_unmatched(e.unmatched);
    }
    // Parameter uncertainty (ferx-core #946): `n_draws` parameter sets, each
    // simulated for every subject and replicate. The engine refuses it together
    // with supplied etas (`E_SUPPLIED_ETAS`) and `n_draws = 0`.
    if let (Some(fr), Some((unc, n_draws))) =
        (fit_result.as_ref(), fit.as_ref().and_then(|f| f.uncertainty.as_ref()))
    {
        // A literal, not `..Default::default()`: `UncertaintySpec` is exhaustive,
        // so a field core adds is a build break here, decided rather than
        // inherited (its `Default` already holds the refused `n_draws = 0`).
        let spec = ferx_core::UncertaintySpec { method: unc.method, n_draws: *n_draws };
        inputs = inputs.with_uncertainty(fr, spec);
    }
    Ok(match ferx_core::simulate_adaptive_run(&run, &parsed.model, &population, &inputs, &policy) {
        // Adaptive returns a list rather than a bare frame, so the warnings ride
        // on the list itself; `ferx_simulate_adaptive()` surfaces them through the
        // same `simulation_warnings` reader the other paths use. `result.warnings`
        // is core's non-fit bundle, reader findings included through its one
        // filter, which on this path also withholds `W_NO_DOSES`: the controller
        // supplies the whole regimen, so an observation grid alone is the normal
        // input (ferx-r #426).
        // The population summary and the variance decomposition (ferx-core
        // #946 PR2/PR3) read the engine's result, which R never holds, so they
        // are computed here, right after the run, and ride on the list. A
        // refusal (probabilities, a non-finite threshold, a design that cannot
        // separate a layer) is the call's error, coded `E_ADAPTIVE_OPTIONS`.
        Ok(result) => {
            let probs = extras.summary.probs;
            let Some(labels) = &labels else {
                let summary = ferx_core::summarize_adaptive(&result, &extras.summary).map_err(refused)?;
                let decomposition = if extras.decompose {
                    Some(ferx_core::decompose_adaptive(&result).map_err(refused)?)
                } else {
                    None
                };
                let list = adaptive_result_to_list(&result, &parsed.model, &summary, probs, decomposition.as_ref());
                let list = attach_sim_warnings(list, occasion_notes, &result);
                return Ok(attach_run_record(list, result.manifest.run.as_ref()));
            };
            // The controller-effect contrast (ferx-core #946 PR4): the reference
            // arm is the same spec with its rules cleared, run on the same
            // inputs, options and seed, so the two arms share every random
            // number by construction. Core still checks the pair, and refuses
            // an empty label.
            let reference = ferx_core::simulate_adaptive_run(
                &run,
                &parsed.model,
                &population,
                &inputs,
                &policy.fixed_reference(),
            )
            .map_err(|e| engine_refusal("ferx_simulate_adaptive: the reference arm: ", e))?;
            let summary = ferx_core::summarize_contrast(&result, &reference, labels, &extras.summary)
                .map_err(refused)?;
            let decomposition = if extras.decompose {
                Some(ferx_core::decompose_contrast(&result, &reference, labels).map_err(refused)?)
            } else {
                None
            };
            let arm = |r: &ferx_core::AdaptiveSimulationResult,
                       s: &ferx_core::AdaptivePopulationSummary,
                       d: Option<&ferx_core::AdaptiveDecomposition>| {
                adaptive_result_to_list(r, &parsed.model, s, probs, d)
            };
            let adaptive = arm(&result, &summary.adaptive, decomposition.as_ref().map(|d| &d.adaptive));
            let reference_list =
                arm(&reference, &summary.reference, decomposition.as_ref().map(|d| &d.reference));
            let difference = adaptive_outcome_tables(
                &summary.difference,
                probs,
                decomposition.as_ref().map(|d| &d.difference),
            );
            let arms: Robj = List::from_pairs(vec![
                // Both arms read the same data, so both carry its occasion
                // notes: shared, they stay untagged in R (#785 review round 2, N1).
                ("adaptive", attach_sim_warnings(adaptive, occasion_notes.clone(), &result)),
                ("reference", attach_sim_warnings(reference_list, occasion_notes, &reference)),
                ("difference", List::from_pairs(difference).into()),
                ("arm_labels", vec![labels.adaptive.clone(), labels.reference.clone()].into()),
            ])
            .into();
            attach_run_record(arms, result.manifest.run.as_ref())
        }
        Err(e) => return Err(engine_refusal("ferx_simulate_adaptive: ", e)),
    })
}

/// The R side's options for an adaptive run beyond the run itself (ferx-core
/// #946 PR2-4), read from the `run_options` list `ferx_simulate_adaptive()`
/// builds: `probs` (three doubles), the summary thresholds
/// as four parallel vectors `threshold_metric` / `threshold_value` /
/// `threshold_analyte` / `threshold_decision` (the last two `NA` for a scalar
/// metric) and `decompose` (logical).
struct AdaptiveRunExtras {
    summary: ferx_core::AdaptiveSummaryOptions,
    decompose: bool,
}

impl AdaptiveRunExtras {
    fn from_r(r: &List) -> std::result::Result<Self, String> {
        let cols: HashMap<&str, Robj> = r.iter().collect();
        let col = |name: &str| -> std::result::Result<Robj, String> {
            cols.get(name)
                .cloned()
                .ok_or_else(|| format!("internal: `run_options${name}` is missing"))
        };
        let mistyped = |name: &str, ty: &str| format!("internal: `run_options${name}` is not {ty}");
        let probs = col("probs")?
            .as_real_vector()
            .ok_or_else(|| mistyped("probs", "a double vector"))?;
        let probs: [f64; 3] = probs.as_slice().try_into().map_err(|_| {
            format!(
                "ferx_simulate_adaptive: `summary_probs` must hold exactly three probabilities, not {}",
                probs.len()
            )
        })?;
        let metric = col("threshold_metric")?
            .as_string_vector()
            .ok_or_else(|| mistyped("threshold_metric", "a character vector"))?;
        let value = col("threshold_value")?
            .as_real_vector()
            .ok_or_else(|| mistyped("threshold_value", "a double vector"))?;
        let analyte: Vec<Option<String>> = Strings::try_from(col("threshold_analyte")?)
            .map_err(|_| mistyped("threshold_analyte", "a character vector"))?
            .iter()
            .map(|s| if s.is_na() { None } else { Some(s.to_string()) })
            .collect();
        let decision: Vec<Option<i32>> = Integers::try_from(col("threshold_decision")?)
            .map_err(|_| mistyped("threshold_decision", "an integer vector"))?
            .iter()
            .map(Option::<i32>::from)
            .collect();
        let n = metric.len();
        if value.len() != n || analyte.len() != n || decision.len() != n {
            return Err("internal: the `run_options` threshold vectors differ in length".to_string());
        }
        // The checks `summarize_adaptive` makes, made here first so the refusal
        // names the R argument and the R metric spelling, not the Rust enum
        // (`CumulativeDose`, `[0.5, 0.1, 0.9]`); the code is core's, and core's
        // own check stays behind it (#779 review, finding 1). Before the run,
        // so a bad option costs no simulation.
        let increasing = probs.windows(2).all(|w| w[0] < w[1]);
        if !probs.iter().all(|p| p.is_finite() && *p > 0.0 && *p < 1.0) || !increasing {
            let shown: Vec<String> = probs.iter().map(|p| r_number(*p)).collect();
            return Err(adaptive_options_refusal(format!(
                "`summary_probs` c({}) must be three probabilities strictly inside (0, 1) and \
                 strictly increasing",
                shown.join(", ")
            )));
        }
        let mut summary = ferx_core::AdaptiveSummaryOptions::default();
        summary.probs = probs;
        for i in 0..n {
            let m = summary_metric_from_r(&metric[i], analyte[i].clone(), decision[i])?;
            if !value[i].is_finite() {
                let what = match (&analyte[i], decision[i]) {
                    (Some(a), Some(d)) => format!("SIGNAL (ANALYTE \"{a}\", DECISION {d})"),
                    _ => metric[i].clone(),
                };
                return Err(adaptive_options_refusal(format!(
                    "`summary_thresholds`: the threshold for {what} is {}; it must be finite",
                    r_number(value[i])
                )));
            }
            summary.thresholds.push((m, value[i]));
        }
        let decompose = col("decompose")?
            .as_bool()
            .ok_or_else(|| mistyped("decompose", "a single logical"))?;
        Ok(Self { summary, decompose })
    }
}

/// The arguments the caller named, which win over the file's own (ferx-core #948), from the
/// `run_args` list `.ferx_run_args()` builds: a zero-length entry is one the caller left out.
/// An integer is cast as this glue always cast it, so a negative `seed` keeps its stream.
fn run_arguments_from_r(r: &Robj) -> std::result::Result<ferx_core::RunArguments, String> {
    let list = r.as_list().ok_or("internal: `run_args` is not a list")?;
    let fields: HashMap<&str, Robj> = list.iter().collect();
    let field = |name: &str| -> std::result::Result<&Robj, String> {
        fields.get(name).ok_or_else(|| format!("internal: `run_args${name}` is missing"))
    };
    let count = |name: &str| Ok::<_, String>(field(name)?.as_integer().map(|v| v.max(0) as usize));
    let mut args = ferx_core::RunArguments::default();
    args.options.seed = field("seed")?.as_integer().map(|v| v as u64);
    args.options.n_sim = count("n_sim")?;
    args.options.n_reps = count("n_reps")?;
    args.options.max_decisions = count("max_decisions")?;
    args.options.verify = field("verify")?.as_bool();
    args.data = field("data")?.as_str().map(str::to_string);
    if field("reference")?.as_bool() == Some(true) {
        let mut reference = ferx_core::AdaptiveReference::default();
        reference.arm_labels = match field("arm_labels")?.as_string_vector().as_deref() {
            Some([a, r]) => Some((a.clone(), r.clone())),
            _ => None,
        };
        args.reference = Some(reference);
    }
    Ok(args)
}

/// The labels of an adaptive run's two arms. Core's check of them
/// (`summarize_contrast`) is made here first, in R's spelling and before the run.
fn reference_arm_labels(
    reference: &ferx_core::AdaptiveReference,
) -> std::result::Result<ferx_core::AdaptiveArmLabels, String> {
    let Some((a, r)) = &reference.arm_labels else {
        return Ok(ferx_core::AdaptiveArmLabels::new(
            "[adaptive_dosing] rules",
            "start dose every due point",
        ));
    };
    if a.trim().is_empty() || r.trim().is_empty() {
        return Err(adaptive_options_refusal(format!(
            "`arm_labels`: each arm needs a label that says what it is; got adaptive '{a}' and \
             reference '{r}'"
        )));
    }
    Ok(ferx_core::AdaptiveArmLabels::new(a, r))
}

/// The dataset of a run started from a file. R has checked one given as an argument, so a
/// missing file is one that a `[data]` block names.
fn run_data_path(run: &ferx_core::ResolvedRun) -> std::result::Result<&str, String> {
    let Some(path) = run.data.as_deref() else {
        return Err("No data supplied. Pass `data`, or add a `[data]` block (`path = ...`) to the \
                    file."
            .to_string());
    };
    if !Path::new(path).exists() {
        let file = run.record.spec_path.as_ref().unwrap_or(&run.record.model_path);
        return Err(format!("the dataset of {file} is missing: there is no file {path}."));
    }
    Ok(path)
}

/// Attach what a run started from a file keeps of it (ferx-core #948): the `verification`
/// table and, when a file can state the run, the `resolved_spec` text.
fn attach_run_record(mut result: Robj, record: Option<&ferx_core::RunRecord>) -> Robj {
    let Some(record) = record else { return result };
    let v = &record.verification;
    let text = |get: fn(&ferx_core::VerificationRow) -> Option<String>| -> Robj {
        v.iter().map(get).collect::<Vec<Option<String>>>().into()
    };
    let real = |get: fn(&ferx_core::VerificationRow) -> Option<f64>| -> Robj {
        v.iter().map(get).collect::<Vec<Option<f64>>>().into()
    };
    let table = r_data_frame(
        vec![
            ("COMPONENT", text(|r| Some(r.component.clone()))),
            ("SOURCE_FILE", text(|r| Some(r.source_file.clone()))),
            ("CHECK", text(|r| Some(r.check.to_string()))),
            ("VARIABLE", text(|r| r.variable.clone())),
            ("N_COMPARED", real(|r| r.n_compared.map(|n| n as f64))),
            ("WORST_ABS", real(|r| r.worst_abs)),
            ("WORST_REL", real(|r| r.worst_rel)),
            ("WORST_AT", text(|r| r.worst_at.clone())),
            ("BOUND", real(|r| r.bound)),
            ("EXPECTED", text(|r| r.expected.clone())),
            ("FOUND", text(|r| r.found.clone())),
            ("PASSED", v.iter().map(|r| r.passed).collect::<Vec<Option<bool>>>().into()),
        ],
        v.len(),
    );
    result.set_attrib("verification", table).unwrap();
    if let Some(text) = &record.resolved_text {
        result.set_attrib("resolved_spec", text.as_str()).unwrap();
    }
    result
}

/// Whether `decompose = TRUE` can separate every layer of this design, checked
/// before the run in R's spelling. It mirrors, condition for condition and in
/// the same order, the private `identifiability(d, s, r, uncertain)` of
/// ferx-core `src/api/adaptive_decomposition.rs` (13e6c8bf: lines 233-251,
/// called at 282), which `decompose_adaptive` applies after the run with
/// `r` = the run's n_reps, `s` = its n_sim, `uncertain` = parameter draws were
/// made and `d` = their count:
///   1. `r < 2`: the within-subject layer is confounded with BSV;
///   2. `s < 2`: BSV is confounded with the parameter layer;
///   3. `uncertain && d < 2`: one draw cannot estimate the parameter layer.
/// Core's own check stays behind this one; if core changes its conditions,
/// change these with it. `n_draws` is `None` without `uncertainty`.
fn check_decomposition_design(
    n_sim: usize,
    n_reps: usize,
    n_draws: Option<usize>,
) -> std::result::Result<(), String> {
    if n_reps < 2 {
        return Err(adaptive_options_refusal(format!(
            "`decompose = TRUE` needs `n_reps` >= 2 to separate the within-subject layer \
             from BSV; got {n_reps}"
        )));
    }
    if n_sim < 2 {
        return Err(adaptive_options_refusal(format!(
            "`decompose = TRUE` needs `n_sim` >= 2 to separate BSV from the parameter layer; \
             got {n_sim}"
        )));
    }
    if let Some(d) = n_draws.filter(|d| *d < 2) {
        return Err(adaptive_options_refusal(format!(
            "`decompose = TRUE` with `uncertainty` needs `uncertainty$n_draws` >= 2 to \
             estimate the parameter layer; got {d}"
        )));
    }
    Ok(())
}

/// A refusal of the adaptive summary options this glue makes before the run,
/// recorded with core's code for them (`E_ADAPTIVE_OPTIONS`), so R classes it
/// exactly as the engine's own refusal of the same options.
fn adaptive_options_refusal(message: String) -> String {
    coded_refusal(
        RecordKind::Engine,
        "E_ADAPTIVE_OPTIONS",
        format!("ferx_simulate_adaptive: {message}"),
    )
}

/// `x` as R prints a double: `NA` for R's `NA_real_` and `NaN` alike (both
/// reach Rust as a NaN), `Inf` / `-Inf`, else the shortest round-trip form.
fn r_number(x: f64) -> String {
    if x.is_nan() {
        "NA".to_string()
    } else if x.is_infinite() {
        if x > 0.0 { "Inf" } else { "-Inf" }.to_string()
    } else {
        format!("{x}")
    }
}

/// A summary threshold's metric from its R spelling: the `label()` of one of
/// core's `AdaptiveSummaryMetric::SCALARS` (the `metrics` column it
/// summarises, ferx-core #3213), or `SIGNAL` with an analyte and a 0-based
/// decision index (as `decisions$DECISION` numbers them).
fn summary_metric_from_r(
    token: &str,
    analyte: Option<String>,
    decision: Option<i32>,
) -> std::result::Result<ferx_core::AdaptiveSummaryMetric, String> {
    if token == "SIGNAL" {
        return match (analyte, decision) {
            (Some(analyte), Some(d)) if d >= 0 => Ok(ferx_core::AdaptiveSummaryMetric::Signal {
                analyte,
                decision_idx: d as usize,
            }),
            (Some(_), Some(d)) => Err(format!(
                "ferx_simulate_adaptive: a `SIGNAL` threshold's `DECISION` is {d}; decisions are \
                 numbered from 0, as `decisions$DECISION`"
            )),
            _ => Err(
                "ferx_simulate_adaptive: a `SIGNAL` threshold needs an `ANALYTE` (the monitor's \
                 name) and a `DECISION` (the 0-based decision index, as `decisions$DECISION`)"
                    .to_string(),
            ),
        };
    }
    if analyte.is_some() || decision.is_some() {
        return Err(format!(
            "ferx_simulate_adaptive: `{token}` is a per-run metric; `ANALYTE` and `DECISION` \
             belong to a `SIGNAL` threshold only"
        ));
    }
    use ferx_core::AdaptiveSummaryMetric as M;
    M::SCALARS
        .iter()
        .find(|m| m.label() == token)
        .cloned()
        .ok_or_else(|| {
            let known: Vec<&str> = M::SCALARS.iter().map(M::label).collect();
            format!(
                "ferx_simulate_adaptive: `{token}` is not a summary metric; expected one of {}, or SIGNAL",
                known.join(", ")
            )
        })
}

/// A per-draw statistic as its R columns `(STATISTIC, THRESHOLD)`: core's
/// `label()` (ferx-core #3213) and the threshold of a `FractionAtLeast`.
fn summary_statistic_to_r(s: ferx_core::AdaptiveSummaryStatistic) -> (&'static str, Option<f64>) {
    let threshold = match s {
        ferx_core::AdaptiveSummaryStatistic::FractionAtLeast(a) => Some(a),
        _ => None,
    };
    (s.label(), threshold)
}

/// The metric's three columns, shared by every summary and decomposition frame.
#[derive(Default)]
struct MetricCols {
    metric: Vec<String>,
    analyte: Vec<Option<String>>,
    decision: Vec<Option<i32>>,
}

impl MetricCols {
    /// `METRIC` is core's `label()` (ferx-core #3213); a `SIGNAL` also fills
    /// `ANALYTE` and `DECISION`, `NA` for a scalar metric.
    fn push(&mut self, m: &ferx_core::AdaptiveSummaryMetric) {
        let (analyte, decision) = match m {
            ferx_core::AdaptiveSummaryMetric::Signal { analyte, decision_idx } => {
                (Some(analyte.clone()), Some(*decision_idx as i32))
            }
            _ => (None, None),
        };
        self.metric.push(m.label().to_string());
        self.analyte.push(analyte);
        self.decision.push(decision);
    }

    fn into_pairs(self) -> Vec<(&'static str, Robj)> {
        vec![
            ("METRIC", self.metric.into()),
            ("ANALYTE", self.analyte.into()),
            ("DECISION", self.decision.into()),
        ]
    }
}

/// Three quantiles per row as the R columns LO / MED / HI (`NA` where core
/// reports none: too few values to resolve that quantile).
fn quantile_cols(q: &[[Option<f64>; 3]]) -> Vec<(&'static str, Robj)> {
    let col = |k: usize| -> Robj { q.iter().map(|v| v[k]).collect::<Vec<Option<f64>>>().into() };
    vec![("LO", col(0)), ("MED", col(1)), ("HI", col(2))]
}

/// [`ferx_core::AdaptivePopulationSummary`] as three R data frames:
/// `summary_rows`, `summary_bands` and `prediction_intervals`. The bands and
/// intervals carry the probabilities of LO / MED / HI as a `probs` attribute:
/// `probs`, the options the summary ran with, never read back from a row
/// (#779 review, finding 8).
fn adaptive_summary_to_r(
    s: &ferx_core::AdaptivePopulationSummary,
    probs: [f64; 3],
) -> (Robj, Robj, Robj) {

    // -- rows: one per (metric, statistic, draw) --
    let mut mc = MetricCols::default();
    let (mut stat, mut thr) = (Vec::new(), Vec::new());
    for r in &s.rows {
        mc.push(&r.metric);
        let (st, th) = summary_statistic_to_r(r.statistic);
        stat.push(st.to_string());
        thr.push(th);
    }
    let mut cols: Vec<(&str, Robj)> =
        vec![("DRAW", s.rows.iter().map(|r| r.draw as i32).collect::<Vec<i32>>().into())];
    cols.extend(mc.into_pairs());
    cols.push(("STATISTIC", stat.into()));
    cols.push(("THRESHOLD", thr.into()));
    cols.push(("VALUE", s.rows.iter().map(|r| r.value).collect::<Vec<Option<f64>>>().into()));
    // The Monte Carlo SE of VALUE (ferx-core #3215): NA where core reports none
    // (a median, fewer than two sims carrying the metric).
    cols.push(("MC_SE", s.rows.iter().map(|r| r.mc_se).collect::<Vec<Option<f64>>>().into()));
    cols.push(("N_RUNS", s.rows.iter().map(|r| r.n_runs as i32).collect::<Vec<i32>>().into()));
    cols.push(("N_MISSING", s.rows.iter().map(|r| r.n_missing as i32).collect::<Vec<i32>>().into()));
    let rows = finish_df(cols, s.rows.len());

    // -- bands: one per (metric, statistic), across draws --
    let mut mc = MetricCols::default();
    let (mut stat, mut thr, mut status, mut q) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for b in &s.bands {
        mc.push(&b.metric);
        let (st, th) = summary_statistic_to_r(b.statistic);
        stat.push(st.to_string());
        thr.push(th);
        let values = match b.status {
            ferx_core::AdaptiveBandStatus::Quantiles(qs) => qs.values,
            _ => [None; 3],
        };
        status.push(b.status.label().to_string());
        q.push(values);
    }
    let mut cols: Vec<(&str, Robj)> = mc.into_pairs();
    cols.push(("STATISTIC", stat.into()));
    cols.push(("THRESHOLD", thr.into()));
    cols.push((
        "N_DRAWS_PRESENT",
        s.bands.iter().map(|b| b.n_draws_present as i32).collect::<Vec<i32>>().into(),
    ));
    cols.push((
        "N_DRAWS_MISSING",
        s.bands.iter().map(|b| b.n_draws_missing as i32).collect::<Vec<i32>>().into(),
    ));
    cols.push(("STATUS", status.into()));
    cols.extend(quantile_cols(&q));
    let mut bands = finish_df(cols, s.bands.len());
    bands.set_attrib("probs", probs.to_vec()).unwrap();

    // -- prediction intervals: one per metric, pooled over every run --
    let pis = &s.prediction_intervals;
    let mut mc = MetricCols::default();
    let mut q = Vec::new();
    for p in pis {
        mc.push(&p.metric);
        q.push(p.quantiles.values);
    }
    let mut cols: Vec<(&str, Robj)> = mc.into_pairs();
    cols.extend(quantile_cols(&q));
    cols.push(("N_RUNS", pis.iter().map(|p| p.n_runs as i32).collect::<Vec<i32>>().into()));
    cols.push(("N_MISSING", pis.iter().map(|p| p.n_missing as i32).collect::<Vec<i32>>().into()));
    let mut intervals = finish_df(cols, pis.len());
    intervals.set_attrib("probs", probs.to_vec()).unwrap();
    (rows, bands, intervals)
}

/// [`ferx_core::AdaptiveDecomposition`] as two R data frames:
/// `variance_components` (the design's `n_draws`, `n_sims` and `n_reps` as
/// attributes) and `variance_skipped`. A subject row is `SCOPE = "subject"`
/// with its `ID`; a population row is `SCOPE = "population"` with `ID = NA`, so
/// a subject whose ID happens to be spelled "population" stays apart.
fn adaptive_decomposition_to_r(
    d: &ferx_core::AdaptiveDecomposition,
) -> (Robj, Robj) {
    use ferx_core::{AdaptiveComponentStatus as St, AdaptiveVarianceScope as Sc};
    let mut mc = MetricCols::default();
    let (mut scope, mut id, mut layer, mut status, mut value, mut mc_se) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    // SCOPE, LAYER and STATUS are core's `label()`s (ferx-core #3213).
    for c in &d.components {
        mc.push(&c.metric);
        scope.push(c.scope.label().to_string());
        id.push(match &c.scope {
            Sc::Subject(s) => Some(s.clone()),
            _ => None,
        });
        layer.push(c.layer.label().to_string());
        let (v, se) = match c.status {
            St::Estimated { value, mc_se } => (Some(value), mc_se),
            _ => (None, None),
        };
        status.push(c.status.label().to_string());
        value.push(v);
        mc_se.push(se);
    }
    let mut cols: Vec<(&str, Robj)> = mc.into_pairs();
    cols.push(("SCOPE", scope.into()));
    cols.push(("ID", subject_id_column(id)));
    cols.push(("LAYER", layer.into()));
    cols.push(("STATUS", status.into()));
    cols.push(("VALUE", value.into()));
    cols.push(("MC_SE", mc_se.into()));
    cols.push((
        "N_SUBJECTS",
        d.components.iter().map(|c| c.n_subjects as i32).collect::<Vec<i32>>().into(),
    ));
    let mut components = finish_df(cols, d.components.len());
    components.set_attrib("n_draws", d.n_draws as i32).unwrap();
    components.set_attrib("n_sims", d.n_sims as i32).unwrap();
    components.set_attrib("n_reps", d.n_reps as i32).unwrap();

    let mut mc = MetricCols::default();
    for k in &d.skipped {
        mc.push(&k.metric);
    }
    let mut cols: Vec<(&str, Robj)> = mc.into_pairs();
    cols.push(("ID", subject_id_column(d.skipped.iter().map(|k| &k.subject))));
    cols.push((
        "N_MISSING",
        d.skipped.iter().map(|k| k.n_missing as i32).collect::<Vec<i32>>().into(),
    ));
    let skipped = finish_df(cols, d.skipped.len());
    (components, skipped)
}


/// Convert an [`AdaptiveSimulationResult`] into a named R list of four data
/// frames: `trajectories` (reusing the standard simulation converter), `doses`
/// (the realized-dose ledger), `decisions` (one row per decision), and `metrics`
/// (one row per realized run — the per-subject outcome summary). The single
/// declarative signal is surfaced as the `SIGNAL` column (the value the
/// controller actually observed — assay-noised when `with_assay_error`) and the
/// `LATENT` column next to it (the noise-free readout it was drawn from; equal to
/// `SIGNAL` for an `Ipred` monitor). The outcome metrics are scored on `LATENT`
/// (ferx-core #946). `REP`, after `SIM` in the ledger, decision and metrics frames,
/// is the 1-based assay replicate of `AdaptiveSimulateOptions::n_reps` (ferx-core
/// #946 PR3): `1` on every row of a run without replicates.
///
/// The population summary (`summary_rows`, `summary_bands`,
/// `prediction_intervals`) and, when requested, the variance decomposition
/// (`variance_components`, `variance_skipped`; `NULL` otherwise) follow the run's
/// own tables (ferx-core #946 PR2/PR3).
fn adaptive_result_to_list(
    result: &ferx_core::AdaptiveSimulationResult,
    model: &CompiledModel,
    summary: &ferx_core::AdaptivePopulationSummary,
    summary_probs: [f64; 3],
    decomposition: Option<&ferx_core::AdaptiveDecomposition>,
) -> Robj {
    let trajectories = sim_results_to_df(&result.trajectories);

    // -- doses: one row per realized dose --
    let l = &result.ledger;
    let first_signal = |sigs: &[ferx_core::ObservedSignal]| sigs.first().map(|s| s.value).unwrap_or(f64::NAN);
    let first_latent = |sigs: &[ferx_core::ObservedSignal]| sigs.first().map(|s| s.latent).unwrap_or(f64::NAN);
    let doses = r_data_frame(
        vec![
            ("DRAW", l.iter().map(|e| e.draw as i32).collect::<Vec<i32>>().into()),
            ("SIM", l.iter().map(|e| e.sim as i32).collect::<Vec<i32>>().into()),
            ("REP", l.iter().map(|e| e.rep as i32).collect::<Vec<i32>>().into()),
            ("ID", subject_id_column(l.iter().map(|e| &e.subject))),
            ("TIME", l.iter().map(|e| e.time).collect::<Vec<f64>>().into()),
            ("AMT", l.iter().map(|e| e.amt).collect::<Vec<f64>>().into()),
            ("CMT", l.iter().map(|e| e.cmt as i32).collect::<Vec<i32>>().into()),
            ("RATE", l.iter().map(|e| e.rate).collect::<Vec<f64>>().into()),
            ("DECISION", l.iter().map(|e| e.decision_idx as i32).collect::<Vec<i32>>().into()),
            ("SIGNAL", l.iter().map(|e| first_signal(&e.observed_signals)).collect::<Vec<f64>>().into()),
            ("LATENT", l.iter().map(|e| first_latent(&e.observed_signals)).collect::<Vec<f64>>().into()),
            ("RULE", l.iter().map(|e| e.rule_fired.clone()).collect::<Vec<String>>().into()),
        ],
        l.len(),
    );

    // -- decisions: one row per decision time, including holds --
    let d = &result.decisions;
    // OUTCOME / N_DOSED come from the engine: `DecisionOutcome` is
    // `#[non_exhaustive]`, and `label()` / `n_dosed()` are exhaustive matches
    // inside ferx-core, so a new variant cannot reach R without a label and a
    // dose count (ferx-core #2581).
    let decisions = r_data_frame(
        vec![
            ("DRAW", d.iter().map(|e| e.draw as i32).collect::<Vec<i32>>().into()),
            ("SIM", d.iter().map(|e| e.sim as i32).collect::<Vec<i32>>().into()),
            ("REP", d.iter().map(|e| e.rep as i32).collect::<Vec<i32>>().into()),
            ("ID", subject_id_column(d.iter().map(|e| &e.subject))),
            ("DECISION", d.iter().map(|e| e.decision_idx as i32).collect::<Vec<i32>>().into()),
            ("TIME", d.iter().map(|e| e.time).collect::<Vec<f64>>().into()),
            ("SIGNAL", d.iter().map(|e| first_signal(&e.observed_signals)).collect::<Vec<f64>>().into()),
            ("LATENT", d.iter().map(|e| first_latent(&e.observed_signals)).collect::<Vec<f64>>().into()),
            ("OUTCOME", d.iter().map(|e| e.outcome.label().to_string()).collect::<Vec<String>>().into()),
            ("N_DOSED", d.iter().map(|e| e.outcome.n_dosed() as i32).collect::<Vec<i32>>().into()),
            // The dosing interval in force after the decision; NA while none is set.
            ("INTERVAL", d.iter().map(|e| e.interval).collect::<Vec<Option<f64>>>().into()),
        ],
        d.len(),
    );

    // -- metrics: one row per realized run (subject, draw, sim) --
    // `Option<f64>` fields (no signal recorded, never discontinued, no
    // `target_window` declared) map to R `NA_real_`; `discontinued` is a logical.
    let m = &result.metrics;
    let metrics = r_data_frame(
        vec![
            ("DRAW", m.iter().map(|e| e.draw as i32).collect::<Vec<i32>>().into()),
            ("SIM", m.iter().map(|e| e.sim as i32).collect::<Vec<i32>>().into()),
            ("REP", m.iter().map(|e| e.rep as i32).collect::<Vec<i32>>().into()),
            ("ID", subject_id_column(m.iter().map(|e| &e.subject))),
            ("CUM_DOSE", m.iter().map(|e| e.cumulative_dose).collect::<Vec<f64>>().into()),
            ("N_DOSES", m.iter().map(|e| e.n_doses as i32).collect::<Vec<i32>>().into()),
            ("N_INCREASES", m.iter().map(|e| e.n_increases as i32).collect::<Vec<i32>>().into()),
            ("N_DECREASES", m.iter().map(|e| e.n_decreases as i32).collect::<Vec<i32>>().into()),
            ("N_HOLDS", m.iter().map(|e| e.n_holds as i32).collect::<Vec<i32>>().into()),
            ("N_NOT_DUE", m.iter().map(|e| e.n_not_due as i32).collect::<Vec<i32>>().into()),
            ("DISCONTINUED", m.iter().map(|e| e.discontinued).collect::<Vec<bool>>().into()),
            ("TIME_TO_DISCONT", m.iter().map(|e| e.time_to_discontinuation).collect::<Vec<Option<f64>>>().into()),
            ("SIGNAL_MIN", m.iter().map(|e| e.signal_min).collect::<Vec<Option<f64>>>().into()),
            ("SIGNAL_MAX", m.iter().map(|e| e.signal_max).collect::<Vec<Option<f64>>>().into()),
            ("SIGNAL_MEAN", m.iter().map(|e| e.signal_mean).collect::<Vec<Option<f64>>>().into()),
            // A fraction of decision *readings* (latent value) inside `target_window`,
            // never a time: ferx-core #946 renamed the field. The old column name is
            // kept as a deprecated duplicate for one release (see NEWS).
            ("PCT_READINGS_IN_WINDOW", m.iter().map(|e| e.pct_readings_in_window).collect::<Vec<Option<f64>>>().into()),
            ("PCT_TIME_IN_WINDOW", m.iter().map(|e| e.pct_readings_in_window).collect::<Vec<Option<f64>>>().into()),
            ("AUC_TARGET_ATTAINMENT", m.iter().map(|e| e.auc_target_attainment).collect::<Vec<Option<f64>>>().into()),
            ("ETA_SUPPLIED", m.iter().map(|e| e.eta_supplied).collect::<Vec<bool>>().into()),
            // ferx-core #944: a drawn subject dosed from its drawn individual
            // parameters under `dose_knowledge = oracle`.
            ("DOSE_ORACLE", m.iter().map(|e| e.dose_oracle).collect::<Vec<bool>>().into()),
        ],
        m.len(),
    );

    let mut pairs = vec![
        ("trajectories", trajectories),
        ("doses", doses),
        ("decisions", decisions),
        ("metrics", metrics),
        ("parameters", drawn_parameters_to_df(&result.parameters, model)),
    ];
    pairs.extend(adaptive_outcome_tables(summary, summary_probs, decomposition));
    List::from_pairs(pairs).into()
}

/// The outcome tables of one summary and its optional decomposition:
/// `summary_rows`, `summary_bands`, `prediction_intervals`, and
/// `variance_components` / `variance_skipped` (`NULL` without a
/// decomposition). One arm's run, or a contrast's difference.
fn adaptive_outcome_tables(
    summary: &ferx_core::AdaptivePopulationSummary,
    summary_probs: [f64; 3],
    decomposition: Option<&ferx_core::AdaptiveDecomposition>,
) -> Vec<(&'static str, Robj)> {
    let (summary_rows, summary_bands, prediction_intervals) = adaptive_summary_to_r(summary, summary_probs);
    let (variance_components, variance_skipped) = match decomposition {
        Some(d) => adaptive_decomposition_to_r(d),
        None => (Robj::from(()), Robj::from(())),
    };
    vec![
        ("summary_rows", summary_rows),
        ("summary_bands", summary_bands),
        ("prediction_intervals", prediction_intervals),
        ("variance_components", variance_components),
        ("variance_skipped", variance_skipped),
    ]
}

/// An adaptive run's parameter draws (ferx-core #946) as an R data frame: one
/// row per draw, `DRAW` (the tag of the rows simulated under it) and then one
/// column per estimated quantity, named and ordered as `fit$cov_matrix` names
/// its rows ([`packed_parameter_entries`]): theta, the Omega elements, sigma,
/// the kappa elements, `[mixture]` overrides and `block_sigma` correlations,
/// each on the scale `fit$theta` / `fit$omega` / `fit$sigma` report it. No rows
/// for a run without uncertainty (the engine's list is empty), with the same
/// columns, so code keyed on `DRAW` runs unchanged. A parameter whose label is
/// itself `DRAW` is renamed `DRAW.1` ([`unique_column_names`]), so the key
/// stays the one `DRAW` column (#763 review, finding 6).
fn drawn_parameters_to_df(draws: &[ferx_core::DrawnParameters], model: &CompiledModel) -> Robj {
    let raw: Vec<String> = std::iter::once("DRAW".to_string())
        .chain(
            packed_parameter_entries(model, &model.default_params)
                .into_iter()
                .map(|(label, _)| label),
        )
        .collect();
    let labels: Vec<String> = unique_column_names(&raw).into_iter().skip(1).collect();
    let rows: Vec<Vec<f64>> = draws
        .iter()
        .map(|d| {
            packed_parameter_entries(model, &d.parameters)
                .into_iter()
                .map(|(_, v)| v)
                .collect()
        })
        .collect();
    let na_if_nan = |v: f64| if v.is_nan() { None } else { Some(v) };
    let mut cols: Vec<(&str, Robj)> = vec![(
        "DRAW",
        draws.iter().map(|d| d.draw as i32).collect::<Vec<i32>>().into(),
    )];
    for (j, label) in labels.iter().enumerate() {
        cols.push((
            label.as_str(),
            rows.iter()
                .map(|r| r.get(j).copied().and_then(na_if_nan))
                .collect::<Vec<Option<f64>>>()
                .into(),
        ));
    }
    finish_df(cols, draws.len())
}

/// `names` made unique for a data frame, first come first kept: a name already
/// taken by an earlier column becomes `<name>.1` (`.2`, ... while that is taken
/// too), a `make.unique()`-style suffix (not identical to it: a name already
/// ending in `.1` is never renumbered, so `a a a.1` gives `a a.1 a.1.1` where
/// `make.unique()` gives `a a.2 a.1`). Callers put their key columns first, so
/// a model quantity that happens to be spelled like a key (`DRAW`, `SIM`, `ID`)
/// is the one renamed and `merge(..., by = )` still finds one key column (#763
/// review, finding 6, for the adaptive `parameters` table).
fn unique_column_names(names: &[String]) -> Vec<String> {
    let order: Vec<usize> = (0..names.len()).collect();
    unique_column_names_in_order(names, &order)
}

/// [`unique_column_names`] with the columns claiming their names in `order` (a
/// permutation of `0..names.len()`) rather than left to right; the result is
/// still in column order. For a frame whose engine-made columns do not all come
/// first, as `ferx_sim_parameters()`'s kappa columns follow the etas.
fn unique_column_names_in_order(names: &[String], order: &[usize]) -> Vec<String> {
    debug_assert_eq!(order.len(), names.len());
    let mut used: std::collections::HashSet<String> = std::collections::HashSet::new();
    let mut out = names.to_vec();
    for &j in order {
        let label = &names[j];
        let mut name = label.clone();
        let mut k = 1;
        while !used.insert(name.clone()) {
            name = format!("{label}.{k}");
            k += 1;
        }
        out[j] = name;
    }
    out
}

/// Simulate with parameter uncertainty propagation.
///
/// For each parameter set drawn from the uncertainty distribution
/// (`method = "asymptotic"` uses the FD covariance matrix; `method = "sir"`
/// reuses SIR resamples) the per-subject eta/eps sampler runs
/// `n_sim_per_draw` times. Returns a long data frame with a leading `DRAW`
/// column so downstream code can compute prediction bands that include
/// parameter uncertainty.
///
/// Both uncertainty sources need data attached to the fit:
/// - "asymptotic" requires `cov_matrix_flat` populated (run `ferx_fit` with
///   `covariance = TRUE`).
/// - "sir" requires `sir_resamples_flat` populated (run with
///   `sir = TRUE` and `sir_keep_samples = TRUE` in `settings`).
///
/// @param model_path Path to .ferx model file
/// @param data_path Path to NONMEM-format CSV (provides population structure)
/// @param theta Fitted theta vector — the ML estimate that anchors the proposal
/// @param omega_flat Row-major flattened fitted omega matrix
/// @param omega_dim Side length of the omega matrix
/// @param sigma Fitted sigma vector
/// @param omega_iov_flat Row-major flattened fitted IOV (kappa) omega matrix;
///   empty when the model declares no `kappa`.
/// @param omega_iov_dim Side length of the IOV omega matrix; 0 when no IOV.
/// @param fit_reading How `data_path` is read (ferx-r #793); see
///   `ferx_rust_simulate_from_fit`.
/// @param iov_occasion `fit$iov_occasion`, the IOV occasion rule the fit ran
///   with (ferx-r #523): the population's occasions are derived with it, as
///   the fit derived them. "" when the fit records none.
/// @param method Uncertainty method: `"asymptotic"` or `"sir"`
/// @param cov_matrix_flat Row-major flattened packed-space covariance matrix
///   (empty when not using asymptotic mode)
/// @param cov_matrix_dim Side length of the covariance matrix (0 when unused)
/// @param sir_resamples_flat Flattened SIR resample pool, row-major
///   (`n_resamples * n_packed` values; empty when not using SIR mode)
/// @param sir_resamples_n Number of SIR resamples (rows)
/// @param sir_resamples_dim Packed-parameter dimension (columns)
/// @param residual_rho Fitted `block_sigma` residual correlations (empty when
///   the model declares none), one per row of `fit$residual_correlations`
/// @param residual_rho_pairs The 1-based `(sigma_i, sigma_j)` pair of each
///   entry of `residual_rho`, flattened `i1, j1, i2, j2, ...`; matched against
///   the model's declared pairs, so the row order does not matter
/// @param mixture_overrides `fit$mixture_overrides`, a `[mixture]` fit's
///   fitted per-class Omega/Sigma override values (ferx-core #1765); empty
///   when the fit carries none
/// @param packed_estimate `fit$packed_estimate`, the optimizer's packed
///   estimate (empty when the fit carries none). Read only for a `[mixture]`
///   fit that records no `mixture_overrides`, whose override values it holds
///   (ferx-core #1765; ferx-r #675).
/// @param n_uncertainty_draws Number of parameter sets to draw from the
///   uncertainty distribution
/// @param n_sim_per_draw Number of eta/eps replicates per parameter draw
/// @param seed Random seed for reproducibility
/// @param horizon TTE administrative horizon of every draw (ferx-core #2003);
///   non-finite or `<= 0` (R's `NULL` arrives as -1) leaves it unset
/// @return Data frame with DRAW, SIM, ID, TIME, CMT, IPRED, DV_SIM, OBSERVED
///   columns. DV_SIM carries the simulated 0/1 outcome for a `[binary_model]`
///   endpoint row; OBSERVED is set only for TTE rows (NA otherwise). A
///   `[mixture]` model adds a trailing integer MIXNUM column (ferx-core #2372).
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_simulate_with_uncertainty(
    model_path: &str,
    data_path: &str,
    theta: Vec<f64>,
    omega_flat: Vec<f64>,
    omega_dim: i32,
    sigma: Vec<f64>,
    omega_iov_flat: Vec<f64>,
    omega_iov_dim: i32,
    method: &str,
    cov_matrix_flat: Vec<f64>,
    cov_matrix_dim: i32,
    sir_resamples_flat: Vec<f64>,
    sir_resamples_n: i32,
    sir_resamples_dim: i32,
    residual_rho: Vec<f64>,
    residual_rho_pairs: Vec<i32>,
    mixture_overrides: Vec<f64>,
    packed_estimate: Vec<f64>,
    fit_bindings: List,
    fit_reading: List,
    iov_occasion: &str,
    n_uncertainty_draws: i32,
    n_sim_per_draw: i32,
    seed: i32,
    horizon: f64,
) -> Robj {
    entry(move || {
        let mut parsed = match ferx_core::parse_full_model_file(Path::new(model_path)) {
            Ok(p) => p,
            Err(e) => return Err(format!("Error parsing model: {e}")),
        };
        // Every record in `data` as a design, or the fit's own records under
        // `selection = "fit"` (ferx-r #793), on the fit's theta layout (#370);
        // see `ferx_rust_simulate_from_fit`.
        let reading = fit_reading_from_r(&fit_reading)?;
        let fitted = fit_bindings_from_r(&fit_bindings)?;
        let (mut population, fingerprint_notes) = read_population_from_fit(
            "ferx_simulate_with_uncertainty",
            &mut parsed,
            model_path,
            data_path,
            &reading,
            &fitted,
            read_design_population,
            true,
        )?;
        // The occasions the fit derived, under its own rule (ferx-r #523); see
        // `derive_fit_occasions`.
        let occasion_notes =
            derive_fit_occasions("ferx_simulate_with_uncertainty", &parsed, &mut population, iov_occasion)?
                .after_fingerprint(fingerprint_notes);

        let uncertainty_method = uncertainty_method_from_r(method)?;
        let unc = FitUncertainty {
            method: uncertainty_method,
            cov_matrix_flat: &cov_matrix_flat,
            cov_matrix_dim,
            sir_resamples_flat: &sir_resamples_flat,
            sir_resamples_n,
            sir_resamples_dim,
        };
        let fit_result = build_fit_result_for_uncertainty(
            &parsed.model,
            &theta,
            &omega_flat,
            omega_dim,
            &sigma,
            &omega_iov_flat,
            omega_iov_dim,
            &unc,
            &residual_rho,
            &residual_rho_pairs,
            &mixture_overrides,
            &packed_estimate,
            &fit_bindings,
        )?;

        let opts = ferx_core::SimulateUncertaintyOptions {
            n_uncertainty_draws: n_uncertainty_draws.max(0) as usize,
            n_sim_per_draw: n_sim_per_draw.max(0) as usize,
            method: uncertainty_method,
            seed: Some(seed as u64),
            // The TTE administrative horizon of every draw (ferx-core #2003); the
            // R side's `NULL` arrives as -1, "unset", as in `ferx_rust_simulate`.
            horizon: (horizon.is_finite() && horizon > 0.0).then_some(horizon),
            // Spread the rest so a field added in ferx-core is additive here rather
            // than an `error[E0063]: missing field` build break (ferx-core #529).
            // Every field this entry point exposes stays explicit: the two counts
            // default to `0`, which would draw nothing, and `method` is a real R
            // argument decoded above, not something to inherit.
            ..Default::default()
        };

        // `output.warnings` carries the skipped-draw notes and core's non-fit bundle,
        // reader findings included through its one filter (ferx-r #426).
        Ok(match ferx_core::simulate_with_uncertainty_diag(&parsed.model, &population, &fit_result, &opts) {
            Ok(mut output) => {
                note_nothing_simulated(&mut output, &population);
                attach_sim_warnings(
                    attach_sim_parameters(sim_results_to_df(&output.results), &output, &parsed.model),
                    occasion_notes,
                    &output,
                )
            }
            Err(e) => return Err(engine_refusal("simulate_with_uncertainty error: ", e)),
        })
    })
}

/// Population predictions from a NLME model.
///
/// @param model_path Path to .ferx model file
/// @param data_path Path to NONMEM-format CSV
/// @return Data frame with ID, TIME, PRED columns
/// @export
#[extendr]
fn ferx_rust_predict(
    model_path: &str,
    data_path: &str,
) -> Robj {
    entry(move || {
        let mut parsed = match ferx_core::parse_full_model_file(Path::new(model_path)) {
            Ok(p) => p,
            Err(e) => return Err(format!("Error parsing model: {e}")),
        };

        // PRED does not depend on the DV -- it is the column `predict()` produces -- so
        // a design template (`DV = .` at every sampling time) is as valid here as it is
        // for `simulate()`, and reading it with the fitting policy would return an
        // empty frame (ferx-core #957, ferx-r #286). `MDV=1` still excludes the record.
        // Without a fit, the records are the ones the model file's
        // `[data_selection]` keeps (ferx-r #905), and only its conditions read the DV.
        let selection = model_file_selection(&parsed)?;
        let mut population = read_design_population(&parsed, data_path, selection.as_ref())?;

        // A level block's theta layout comes from this design: the model's own
        // initial values drive it, so the design's levels are the right ones
        // (ferx-r #370). No-op for a model with no level block.
        bind_design(&mut parsed, model_path, &mut population)
            .map_err(|e| e.refusal(""))?;
        // The occasions a model-file `iov_occasion` rule derives (ferx-r #523):
        // the reader fills them from `iov_column` only.
        let occasion_notes = derive_file_occasions(&parsed, &mut population);
        note_nothing_to_predict(&mut population);

        let output = ferx_core::predict_diag(&parsed.model, &population, &parsed.model.default_params)
            .map_err(|e| engine_refusal("Error predicting: ", e))?;
        let results = &output.results;

        let id: Vec<String> = results.iter().map(|r| r.id.clone()).collect();
        let time: Vec<f64> = results.iter().map(|r| r.time).collect();
        let pred: Vec<f64> = results.iter().map(|r| r.pred).collect();

        // Core's non-fit bundle (ferx-r #426): parse, model/data,
        // experimental-feature and ODE-solver findings, and the data reader's
        // findings through core's one filter -- never `population.warnings` raw,
        // which still holds the ones a compartment-free model makes moot.
        Ok(attach_sim_warnings(
            r_data_frame(
                vec![("ID", subject_id_column(id)), ("TIME", time.into()), ("PRED", pred.into())],
                results.len(),
            ),
            occasion_notes,
            &output,
        ))
    })
}

/// Population predictions using fitted parameters.
///
/// @param model_path Path to .ferx model file
/// @param data_path Path to NONMEM-format CSV
/// @param theta Fitted theta vector
/// @param omega_flat Row-major flattened omega matrix
/// @param omega_dim Side length of the omega matrix
/// @param sigma Fitted sigma vector
/// @param omega_iov_flat Row-major flattened fitted IOV (kappa) omega matrix;
///   empty when the model declares no `kappa`.
/// @param omega_iov_dim Side length of the IOV omega matrix; 0 when no IOV.
/// @param mixture_overrides `fit$mixture_overrides`, a `[mixture]` fit's
///   fitted per-class Omega/Sigma override values (ferx-core #1765); empty
///   when the fit carries none. Each class is rebuilt from the fitted base
///   Omega/Sigma plus these (ferx-r #672).
/// @param packed_estimate `fit$packed_estimate`, the optimizer's packed
///   estimate (empty when the fit carries none). Read only for a `[mixture]`
///   fit that records no `mixture_overrides`, whose override values it holds
///   (ferx-core #1765; ferx-r #675).
/// @param fit_reading How `data_path` is read (ferx-r #793); see
///   `ferx_rust_simulate_from_fit`.
/// @param iov_occasion `fit$iov_occasion`, the IOV occasion rule the fit ran
///   with (ferx-r #523): the population's occasions are derived with it, as
///   the fit derived them. "" when the fit records none.
/// @return Data frame with ID, TIME, PRED columns
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_predict_from_fit(
    model_path: &str,
    data_path: &str,
    theta: Vec<f64>,
    omega_flat: Vec<f64>,
    omega_dim: i32,
    sigma: Vec<f64>,
    omega_iov_flat: Vec<f64>,
    omega_iov_dim: i32,
    residual_rho: Vec<f64>,
    residual_rho_pairs: Vec<i32>,
    mixture_overrides: Vec<f64>,
    packed_estimate: Vec<f64>,
    fit_bindings: List,
    fit_reading: List,
    iov_occasion: &str,
) -> Robj {
    entry(move || {
        let mut parsed = match ferx_core::parse_full_model_file(Path::new(model_path)) {
            Ok(p) => p,
            Err(e) => return Err(format!("Error parsing model: {e}")),
        };

        // `predict()` never reads the DV -- PRED is the column it produces -- so a
        // design template (`DV = .` at every sampling time) is as valid here as it is
        // for `simulate()`, and reading it with the fitting policy would return an
        // empty frame (ferx-core #957, ferx-r #286). `MDV=1` still excludes the record.
        // Under `selection = "fit"` the fit's own records instead (ferx-r #793). Either
        // way on the fit's theta layout (ferx-r #370).
        let reading = fit_reading_from_r(&fit_reading)?;
        let fitted = fit_bindings_from_r(&fit_bindings)?;
        let (mut population, fingerprint_notes) = read_population_from_fit(
            "ferx_predict",
            &mut parsed,
            model_path,
            data_path,
            &reading,
            &fitted,
            read_design_population,
            true,
        )?;
        // The occasions the fit derived, under its own rule (ferx-r #523); see
        // `derive_fit_occasions`.
        let occasion_notes =
            derive_fit_occasions("ferx_predict", &parsed, &mut population, iov_occasion)?
                .after_fingerprint(fingerprint_notes);
        note_nothing_to_predict(&mut population);

        let params = match params_from_fit(
            &parsed.model,
            &theta,
            &omega_flat,
            omega_dim,
            &sigma,
            &omega_iov_flat,
            omega_iov_dim,
            &residual_rho,
            &residual_rho_pairs,
            &mixture_overrides,
            &packed_estimate,
            MixtureClasses::NotRead,
        ) {
            Ok(p) => p,
            Err(e) => return Err(e),
        };

        let output = ferx_core::predict_diag(&parsed.model, &population, &params)
            .map_err(|e| engine_refusal("Error predicting: ", e))?;
        let results = &output.results;

        let id: Vec<String> = results.iter().map(|r| r.id.clone()).collect();
        let time: Vec<f64> = results.iter().map(|r| r.time).collect();
        let pred: Vec<f64> = results.iter().map(|r| r.pred).collect();

        // Core's non-fit bundle; see `ferx_rust_predict` (ferx-r #426).
        Ok(attach_sim_warnings(
            r_data_frame(
                vec![("ID", subject_id_column(id)), ("TIME", time.into()), ("PRED", pred.into())],
                results.len(),
            ),
            occasion_notes,
            &output,
        ))
    })
}

/// Flatten survival-function predictions into an R data frame (one row per
/// subject × TTE CMT × time-grid point).
fn survival_results_to_df(results: &[ferx_core::SurvivalPredictionResult]) -> Robj {
    let id: Vec<String> = results.iter().map(|r| r.id.clone()).collect();
    let cmt: Vec<i32> = results.iter().map(|r| r.cmt as i32).collect();
    let time: Vec<f64> = results.iter().map(|r| r.time).collect();
    let survival: Vec<f64> = results.iter().map(|r| r.survival).collect();
    let cum_hazard: Vec<f64> = results.iter().map(|r| r.cum_hazard).collect();
    let hazard: Vec<f64> = results.iter().map(|r| r.hazard).collect();
    // Competing-risks quantities (ferx-core #501): cause-specific cumulative
    // incidence and all-cause survival. For a single TTE endpoint cif == 1 -
    // survival and survival_all == survival; across causes Σ cif + survival_all = 1.
    let cif: Vec<f64> = results.iter().map(|r| r.cif).collect();
    let survival_all: Vec<f64> = results.iter().map(|r| r.survival_all).collect();
    let median_survival: Vec<f64> = results.iter().map(|r| r.median_survival).collect();
    let mean_survival: Vec<f64> = results.iter().map(|r| r.mean_survival).collect();
    r_data_frame(
        vec![
            ("ID", subject_id_column(id)),
            ("CMT", cmt.into()),
            ("TIME", time.into()),
            ("survival", survival.into()),
            ("cum_hazard", cum_hazard.into()),
            ("hazard", hazard.into()),
            ("cif", cif.into()),
            ("survival_all", survival_all.into()),
            ("median_survival", median_survival.into()),
            ("mean_survival", mean_survival.into()),
        ],
        results.len(),
    )
}

/// Survival-function predictions for TTE endpoints from a NLME model.
///
/// @param model_path Path to .ferx model file
/// @param data_path Path to NONMEM-format CSV
/// @param times Time grid at which S(t), H(t), h(t) are evaluated
/// @return Data frame with ID, CMT, TIME, survival, cum_hazard, hazard, cif,
///   survival_all, median_survival, mean_survival
/// @export
#[extendr]
fn ferx_rust_predict_survival(model_path: &str, data_path: &str, times: Vec<f64>) -> Robj {
    entry(move || {
        let mut parsed = match ferx_core::parse_full_model_file(Path::new(model_path)) {
            Ok(p) => p,
            Err(e) => return Err(format!("Error parsing model: {e}")),
        };

        // Without a fit, the records are the ones the model file's
        // `[data_selection]` keeps (ferx-r #905).
        let selection = model_file_selection(&parsed)?;
        let mut population = read_vpc_tte_population(&parsed, data_path, selection.as_ref())?;

        // A level block's theta layout comes from this design: the model's own
        // initial values drive it, so the design's levels are the right ones
        // (ferx-r #370). No-op for a model with no level block.
        bind_design(&mut parsed, model_path, &mut population)
            .map_err(|e| e.refusal(""))?;
        // The occasions a model-file `iov_occasion` rule derives (ferx-r #523):
        // the reader fills them from `iov_column` only.
        let occasion_notes = derive_file_occasions(&parsed, &mut population);

        let output = ferx_core::predict_survival_diag(
            &parsed.model,
            &population,
            &parsed.model.default_params,
            &times,
        )
        .map_err(|e| engine_refusal("Error predicting: ", e))?;
        // The rule-over-column note, if any, then core's non-fit bundle (ferx-r
        // #433): parse, data-reader (through core's one filter), model/data,
        // experimental-feature and ODE-solver findings; see `ferx_rust_predict`.
        Ok(attach_sim_warnings(
            survival_results_to_df(&output.results),
            occasion_notes,
            &output,
        ))
    })
}

/// Survival-function predictions for TTE endpoints using fitted parameters.
///
/// @param model_path Path to .ferx model file
/// @param data_path Path to NONMEM-format CSV
/// @param times Time grid at which S(t), H(t), h(t) are evaluated
/// @param theta Fitted theta vector
/// @param omega_flat Row-major flattened omega matrix
/// @param omega_dim Side length of the omega matrix
/// @param sigma Fitted sigma vector
/// @param omega_iov_flat Row-major flattened fitted IOV (kappa) omega matrix;
///   empty when the model declares no `kappa`.
/// @param omega_iov_dim Side length of the IOV omega matrix; 0 when no IOV.
/// @param mixture_overrides `fit$mixture_overrides`, a `[mixture]` fit's
///   fitted per-class Omega/Sigma override values (ferx-core #1765); empty
///   when the fit carries none. Each class is rebuilt from the fitted base
///   Omega/Sigma plus these (ferx-r #672).
/// @param packed_estimate `fit$packed_estimate`, the optimizer's packed
///   estimate (empty when the fit carries none). Read only for a `[mixture]`
///   fit that records no `mixture_overrides`, whose override values it holds
///   (ferx-core #1765; ferx-r #675).
/// @param fit_reading How `data_path` is read (ferx-r #793); see
///   `ferx_rust_simulate_from_fit`.
/// @param iov_occasion `fit$iov_occasion`, the IOV occasion rule the fit ran
///   with (ferx-r #523): the population's occasions are derived with it, as
///   the fit derived them. "" when the fit records none.
/// @param individual `FALSE` for the population (eta = 0) curves; `TRUE` for
///   each subject's curves at its row of `eta_ids` / `eta_names` / `eta_flat`
///   (ferx-core #1885).
/// @param eta_ids Subject IDs of the supplied etas, verbatim (`fit$ebe_etas$ID`);
///   ignored unless `individual`.
/// @param eta_names The eta names, in the model's order.
/// @param eta_flat Row-major `length(eta_ids)` x `length(eta_names)` etas.
/// @return Data frame with ID, CMT, TIME, survival, cum_hazard, hazard, cif,
///   survival_all, median_survival, mean_survival
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_predict_survival_from_fit(
    model_path: &str,
    data_path: &str,
    times: Vec<f64>,
    theta: Vec<f64>,
    omega_flat: Vec<f64>,
    omega_dim: i32,
    sigma: Vec<f64>,
    omega_iov_flat: Vec<f64>,
    omega_iov_dim: i32,
    residual_rho: Vec<f64>,
    residual_rho_pairs: Vec<i32>,
    mixture_overrides: Vec<f64>,
    packed_estimate: Vec<f64>,
    fit_bindings: List,
    fit_reading: List,
    iov_occasion: &str,
    individual: bool,
    eta_ids: Vec<String>,
    eta_names: Vec<String>,
    eta_flat: Vec<f64>,
) -> Robj {
    entry(move || {
        let mut parsed = match ferx_core::parse_full_model_file(Path::new(model_path)) {
            Ok(p) => p,
            Err(e) => return Err(format!("Error parsing model: {e}")),
        };

        // Every subject in `data`, or the fit's own under `selection = "fit"`
        // (ferx-r #793), on the fit's theta layout (ferx-r #370).
        let reading = fit_reading_from_r(&fit_reading)?;
        let fitted = fit_bindings_from_r(&fit_bindings)?;
        let (mut population, fingerprint_notes) = read_population_from_fit(
            "ferx_predict_survival",
            &mut parsed,
            model_path,
            data_path,
            &reading,
            &fitted,
            read_vpc_tte_population,
            false,
        )?;
        // The occasions the fit derived, under its own rule (ferx-r #523); see
        // `derive_fit_occasions`.
        let occasion_notes =
            derive_fit_occasions("ferx_predict_survival", &parsed, &mut population, iov_occasion)?
                .after_fingerprint(fingerprint_notes);

        // Each subject's own etas (ferx-core #1885), as the R side read them off
        // `fit$ebe_etas`. The engine checks the names against the model's and
        // refuses a population subject without a row, or a `[mixture]` model.
        let supplied = if individual {
            let n = eta_names.len();
            let rows: Vec<Vec<f64>> = if n == 0 {
                vec![Vec::new(); eta_ids.len()]
            } else {
                eta_flat.chunks(n).map(<[f64]>::to_vec).collect()
            };
            Some(
                ferx_core::SuppliedEtas::from_table(eta_ids, eta_names, rows)
                    .map_err(|e| engine_refusal("Error predicting: ", e))?,
            )
        } else {
            None
        };

        let params = match params_from_fit(
            &parsed.model,
            &theta,
            &omega_flat,
            omega_dim,
            &sigma,
            &omega_iov_flat,
            omega_iov_dim,
            &residual_rho,
            &residual_rho_pairs,
            &mixture_overrides,
            &packed_estimate,
            MixtureClasses::NotRead,
        ) {
            Ok(p) => p,
            Err(e) => return Err(e),
        };

        let output = match &supplied {
            Some(etas) => ferx_core::predict_survival_at_etas_diag(
                &parsed.model,
                &population,
                &params,
                etas,
                &times,
            ),
            None => ferx_core::predict_survival_diag(&parsed.model, &population, &params, &times),
        }
        .map_err(|e| engine_refusal("Error predicting: ", e))?;
        // The legacy-fit occasion note, if any, then core's non-fit bundle; see
        // `ferx_rust_predict_survival` (ferx-r #433).
        Ok(attach_sim_warnings(
            survival_results_to_df(&output.results),
            occasion_notes,
            &output,
        ))
    })
}

/// Kaplan-Meier VPC for a TTE endpoint at the model file's initial values
/// (ferx-core #1886). A single-event endpoint gets core's `vpc_tte`; a
/// repeated-events (RTTE) endpoint gets core's `vpc_rtte` (#1886 PR2): the mean
/// cumulative function and Kaplan-Meier curves by event order.
///
/// @param model_path Path to .ferx model file
/// @param data_path Path to NONMEM-format CSV with the observed TTE records
/// @param n_sim Number of replicates
/// @param seed Random seed for the replicates and the censoring draws
/// @param probs Three band probabilities, strictly increasing inside (0, 1)
/// @param grid "auto", "all_steps" or "times"
/// @param grid_times The grid when `grid` is "times"; ignored otherwise
/// @param censoring "observed" or "horizon"
/// @param stratify "none", "dose" or "covariate"
/// @param strata_covariate The covariate when `stratify` is "covariate"
/// @param cmt The TTE endpoint; `<= 0` lets the engine pick the only one
/// @param horizon The simulation horizon; non-finite or `<= 0` means the
///   latest time recorded on the endpoint
/// @param max_order The highest event order of an RTTE endpoint's curves;
///   `<= 0` lets the engine choose. Refused on a single-event endpoint.
/// @return A list with `kind` ("km" or "rtte"): cmt, horizon, n_sim, probs,
///   censoring and `strata`, one list per stratum; see `vpc_tte_to_list` and
///   `vpc_rtte_to_list`. The engine's warnings are its `simulation_warnings`
///   attribute.
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_vpc_tte(
    model_path: &str,
    data_path: &str,
    n_sim: i32,
    seed: i32,
    probs: Vec<f64>,
    grid: &str,
    grid_times: Vec<f64>,
    censoring: &str,
    stratify: &str,
    strata_covariate: &str,
    cmt: i32,
    horizon: f64,
    max_order: i32,
) -> Robj {
    entry(move || {
        let opts = vpc_tte_options(
            "ferx_vpc_tte",
            n_sim, seed, &probs, grid, grid_times, censoring, stratify, strata_covariate, cmt,
            horizon,
        )?;
        let run = VpcRun::at_model_file(model_path, data_path)?;
        run.km_or_rtte(opts, max_order)
    })
}

/// Kaplan-Meier VPC for a TTE endpoint at a fit's parameters (ferx-core
/// #1886); RTTE endpoints as in `ferx_rust_vpc_tte`. The fit arguments are
/// those of `ferx_rust_simulate_from_fit`; the rest those of
/// `ferx_rust_vpc_tte`.
///
/// @param model_path Path to .ferx model file
/// @param data_path Path to NONMEM-format CSV with the observed TTE records
/// @param theta Fitted theta vector
/// @param omega_flat Row-major flattened omega matrix
/// @param omega_dim Side length of the omega matrix
/// @param sigma Fitted sigma vector
/// @param omega_iov_flat Row-major flattened fitted IOV (kappa) omega matrix
/// @param omega_iov_dim Side length of the IOV omega matrix; 0 when no IOV
/// @param residual_rho Fitted residual correlations
/// @param residual_rho_pairs Their endpoint pairs
/// @param mixture_overrides `fit$mixture_overrides`
/// @param packed_estimate `fit$packed_estimate`, the optimizer's packed
///   estimate (empty when the fit carries none). Read only for a `[mixture]`
///   fit that records no `mixture_overrides`, whose override values it holds
///   (ferx-core #1765; ferx-r #675).
/// @param fit_bindings The fit's data bindings
/// @param fit_reading How `data_path` is read (ferx-r #793); see
///   `ferx_rust_simulate_from_fit`
/// @param iov_occasion `fit$iov_occasion`
/// @param n_sim Number of replicates
/// @param seed Random seed
/// @param probs Three band probabilities
/// @param grid "auto", "all_steps" or "times"
/// @param grid_times The grid when `grid` is "times"
/// @param censoring "observed" or "horizon"
/// @param stratify "none", "dose" or "covariate"
/// @param strata_covariate The covariate when `stratify` is "covariate"
/// @param cmt The TTE endpoint; `<= 0` for the only one
/// @param horizon The simulation horizon; non-finite or `<= 0` for the default
/// @param max_order The highest RTTE event order; `<= 0` for the engine's choice
/// @return As `ferx_rust_vpc_tte`.
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_vpc_tte_from_fit(
    model_path: &str,
    data_path: &str,
    theta: Vec<f64>,
    omega_flat: Vec<f64>,
    omega_dim: i32,
    sigma: Vec<f64>,
    omega_iov_flat: Vec<f64>,
    omega_iov_dim: i32,
    residual_rho: Vec<f64>,
    residual_rho_pairs: Vec<i32>,
    mixture_overrides: Vec<f64>,
    packed_estimate: Vec<f64>,
    fit_bindings: List,
    fit_reading: List,
    iov_occasion: &str,
    n_sim: i32,
    seed: i32,
    probs: Vec<f64>,
    grid: &str,
    grid_times: Vec<f64>,
    censoring: &str,
    stratify: &str,
    strata_covariate: &str,
    cmt: i32,
    horizon: f64,
    max_order: i32,
) -> Robj {
    entry(move || {
        let opts = vpc_tte_options(
            "ferx_vpc_tte",
            n_sim, seed, &probs, grid, grid_times, censoring, stratify, strata_covariate, cmt,
            horizon,
        )?;
        let run = VpcRun::at_fit(
            "ferx_vpc_tte",
            model_path,
            data_path,
            FitParams {
                theta: &theta,
                omega_flat: &omega_flat,
                omega_dim,
                sigma: &sigma,
                omega_iov_flat: &omega_iov_flat,
                omega_iov_dim,
                residual_rho: &residual_rho,
                residual_rho_pairs: &residual_rho_pairs,
                mixture_overrides: &mixture_overrides,
                packed_estimate: &packed_estimate,
            },
            &fit_bindings,
            &fit_reading,
            iov_occasion,
        )?;
        run.km_or_rtte(opts, max_order)
    })
}

/// Kaplan-Meier mean covariate (KMMC) VPC for a single-event TTE endpoint at
/// the model file's initial values (ferx-core #1886 PR3, `vpc_kmmc`). The
/// arguments are those of `ferx_rust_vpc_tte` without `max_order`, then
/// `covariate`, `level` and `min_at_risk`.
///
/// @param model_path Path to .ferx model file
/// @param data_path Path to NONMEM-format CSV with the observed TTE records
/// @param n_sim Number of replicates
/// @param seed Random seed
/// @param probs Three band probabilities
/// @param grid "auto", "all_steps" or "times"
/// @param grid_times The grid when `grid` is "times"
/// @param censoring "observed" or "horizon"
/// @param stratify "none", "dose" or "covariate"
/// @param strata_covariate The covariate when `stratify` is "covariate"
/// @param cmt The TTE endpoint; `<= 0` for the only one
/// @param horizon The simulation horizon; non-finite or `<= 0` for the default
/// @param covariate The baseline covariate whose at-risk mean is taken
/// @param level The value whose at-risk share is taken instead of the mean;
///   NaN for the mean
/// @param min_at_risk A curve is undefined where fewer subjects are at risk
/// @return A list: cmt, covariate, level, horizon, n_sim, probs, min_at_risk,
///   censoring and `strata`; see `vpc_kmmc_to_list`.
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_vpc_kmmc(
    model_path: &str,
    data_path: &str,
    n_sim: i32,
    seed: i32,
    probs: Vec<f64>,
    grid: &str,
    grid_times: Vec<f64>,
    censoring: &str,
    stratify: &str,
    strata_covariate: &str,
    cmt: i32,
    horizon: f64,
    covariate: &str,
    level: f64,
    min_at_risk: i32,
) -> Robj {
    entry(move || {
        let vpc = vpc_tte_options(
            "ferx_vpc_kmmc",
            n_sim, seed, &probs, grid, grid_times, censoring, stratify, strata_covariate, cmt,
            horizon,
        )?;
        let run = VpcRun::at_model_file(model_path, data_path)?;
        run.kmmc(vpc, covariate, level, min_at_risk)
    })
}

/// KMMC VPC at a fit's parameters. The fit arguments are those of
/// `ferx_rust_vpc_tte_from_fit`; the rest those of `ferx_rust_vpc_kmmc`.
///
/// @param model_path Path to .ferx model file
/// @param data_path Path to NONMEM-format CSV with the observed TTE records
/// @param theta Fitted theta vector
/// @param omega_flat Row-major flattened omega matrix
/// @param omega_dim Side length of the omega matrix
/// @param sigma Fitted sigma vector
/// @param omega_iov_flat Row-major flattened fitted IOV (kappa) omega matrix
/// @param omega_iov_dim Side length of the IOV omega matrix; 0 when no IOV
/// @param residual_rho Fitted residual correlations
/// @param residual_rho_pairs Their endpoint pairs
/// @param mixture_overrides `fit$mixture_overrides`
/// @param packed_estimate `fit$packed_estimate`, the optimizer's packed
///   estimate (empty when the fit carries none). Read only for a `[mixture]`
///   fit that records no `mixture_overrides`, whose override values it holds
///   (ferx-core #1765; ferx-r #675).
/// @param fit_bindings The fit's data bindings
/// @param fit_reading How `data_path` is read (ferx-r #793); see
///   `ferx_rust_simulate_from_fit`
/// @param iov_occasion `fit$iov_occasion`
/// @param n_sim Number of replicates
/// @param seed Random seed
/// @param probs Three band probabilities
/// @param grid "auto", "all_steps" or "times"
/// @param grid_times The grid when `grid` is "times"
/// @param censoring "observed" or "horizon"
/// @param stratify "none", "dose" or "covariate"
/// @param strata_covariate The covariate when `stratify` is "covariate"
/// @param cmt The TTE endpoint; `<= 0` for the only one
/// @param horizon The simulation horizon; non-finite or `<= 0` for the default
/// @param covariate The baseline covariate whose at-risk mean is taken
/// @param level The value whose at-risk share is taken; NaN for the mean
/// @param min_at_risk A curve is undefined where fewer subjects are at risk
/// @return As `ferx_rust_vpc_kmmc`.
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_vpc_kmmc_from_fit(
    model_path: &str,
    data_path: &str,
    theta: Vec<f64>,
    omega_flat: Vec<f64>,
    omega_dim: i32,
    sigma: Vec<f64>,
    omega_iov_flat: Vec<f64>,
    omega_iov_dim: i32,
    residual_rho: Vec<f64>,
    residual_rho_pairs: Vec<i32>,
    mixture_overrides: Vec<f64>,
    packed_estimate: Vec<f64>,
    fit_bindings: List,
    fit_reading: List,
    iov_occasion: &str,
    n_sim: i32,
    seed: i32,
    probs: Vec<f64>,
    grid: &str,
    grid_times: Vec<f64>,
    censoring: &str,
    stratify: &str,
    strata_covariate: &str,
    cmt: i32,
    horizon: f64,
    covariate: &str,
    level: f64,
    min_at_risk: i32,
) -> Robj {
    entry(move || {
        let vpc = vpc_tte_options(
            "ferx_vpc_kmmc",
            n_sim, seed, &probs, grid, grid_times, censoring, stratify, strata_covariate, cmt,
            horizon,
        )?;
        let run = VpcRun::at_fit(
            "ferx_vpc_kmmc",
            model_path,
            data_path,
            FitParams {
                theta: &theta,
                omega_flat: &omega_flat,
                omega_dim,
                sigma: &sigma,
                omega_iov_flat: &omega_iov_flat,
                omega_iov_dim,
                residual_rho: &residual_rho,
                residual_rho_pairs: &residual_rho_pairs,
                mixture_overrides: &mixture_overrides,
                packed_estimate: &packed_estimate,
            },
            &fit_bindings,
            &fit_reading,
            iov_occasion,
        )?;
        run.kmmc(vpc, covariate, level, min_at_risk)
    })
}

/// Cumulative-incidence VPC for competing risks at the model file's initial
/// values (ferx-core #1887, `vpc_cif`): every TTE endpoint of the model is a
/// cause. The arguments are those of `ferx_rust_vpc_tte` without `cmt` and
/// `max_order`: `vpc_cif` takes every TTE endpoint and never resolves one.
///
/// @param model_path Path to .ferx model file
/// @param data_path Path to NONMEM-format CSV with the observed TTE records
/// @param n_sim Number of replicates
/// @param seed Random seed for the replicates and the censoring draws
/// @param probs Three band probabilities, strictly increasing inside (0, 1)
/// @param grid "auto", "all_steps" or "times"
/// @param grid_times The grid when `grid` is "times"; ignored otherwise
/// @param censoring "observed" or "horizon"
/// @param stratify "none", "dose" or "covariate"
/// @param strata_covariate The covariate when `stratify` is "covariate"
/// @param horizon The simulation horizon; non-finite or `<= 0` means the
///   latest time recorded on a cause
/// @return A list: kind ("cif"), cmts, horizon, n_sim, probs, censoring and
///   `strata`; see `vpc_cif_to_list`. The engine's warnings are its
///   `simulation_warnings` attribute.
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_vpc_cif(
    model_path: &str,
    data_path: &str,
    n_sim: i32,
    seed: i32,
    probs: Vec<f64>,
    grid: &str,
    grid_times: Vec<f64>,
    censoring: &str,
    stratify: &str,
    strata_covariate: &str,
    horizon: f64,
) -> Robj {
    entry(move || {
        let vpc = vpc_tte_options(
            "ferx_vpc_cif",
            n_sim, seed, &probs, grid, grid_times, censoring, stratify, strata_covariate, 0,
            horizon,
        )?;
        let run = VpcRun::at_model_file(model_path, data_path)?;
        run.cif(vpc)
    })
}

/// Cumulative-incidence VPC at a fit's parameters. The fit arguments are those
/// of `ferx_rust_vpc_tte_from_fit`; the rest those of `ferx_rust_vpc_cif`.
///
/// @param model_path Path to .ferx model file
/// @param data_path Path to NONMEM-format CSV with the observed TTE records
/// @param theta Fitted theta vector
/// @param omega_flat Row-major flattened omega matrix
/// @param omega_dim Side length of the omega matrix
/// @param sigma Fitted sigma vector
/// @param omega_iov_flat Row-major flattened fitted IOV (kappa) omega matrix
/// @param omega_iov_dim Side length of the IOV omega matrix; 0 when no IOV
/// @param residual_rho Fitted residual correlations
/// @param residual_rho_pairs Their endpoint pairs
/// @param mixture_overrides `fit$mixture_overrides`
/// @param packed_estimate `fit$packed_estimate`, the optimizer's packed
///   estimate (empty when the fit carries none). Read only for a `[mixture]`
///   fit that records no `mixture_overrides`, whose override values it holds
///   (ferx-core #1765; ferx-r #675).
/// @param fit_bindings The fit's data bindings
/// @param fit_reading How `data_path` is read (ferx-r #793); see
///   `ferx_rust_simulate_from_fit`
/// @param iov_occasion `fit$iov_occasion`
/// @param n_sim Number of replicates
/// @param seed Random seed
/// @param probs Three band probabilities
/// @param grid "auto", "all_steps" or "times"
/// @param grid_times The grid when `grid` is "times"
/// @param censoring "observed" or "horizon"
/// @param stratify "none", "dose" or "covariate"
/// @param strata_covariate The covariate when `stratify` is "covariate"
/// @param horizon The simulation horizon; non-finite or `<= 0` for the default
/// @return As `ferx_rust_vpc_cif`.
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_vpc_cif_from_fit(
    model_path: &str,
    data_path: &str,
    theta: Vec<f64>,
    omega_flat: Vec<f64>,
    omega_dim: i32,
    sigma: Vec<f64>,
    omega_iov_flat: Vec<f64>,
    omega_iov_dim: i32,
    residual_rho: Vec<f64>,
    residual_rho_pairs: Vec<i32>,
    mixture_overrides: Vec<f64>,
    packed_estimate: Vec<f64>,
    fit_bindings: List,
    fit_reading: List,
    iov_occasion: &str,
    n_sim: i32,
    seed: i32,
    probs: Vec<f64>,
    grid: &str,
    grid_times: Vec<f64>,
    censoring: &str,
    stratify: &str,
    strata_covariate: &str,
    horizon: f64,
) -> Robj {
    entry(move || {
        let vpc = vpc_tte_options(
            "ferx_vpc_cif",
            n_sim, seed, &probs, grid, grid_times, censoring, stratify, strata_covariate, 0,
            horizon,
        )?;
        let run = VpcRun::at_fit(
            "ferx_vpc_cif",
            model_path,
            data_path,
            FitParams {
                theta: &theta,
                omega_flat: &omega_flat,
                omega_dim,
                sigma: &sigma,
                omega_iov_flat: &omega_iov_flat,
                omega_iov_dim,
                residual_rho: &residual_rho,
                residual_rho_pairs: &residual_rho_pairs,
                mixture_overrides: &mixture_overrides,
                packed_estimate: &packed_estimate,
            },
            &fit_bindings,
            &fit_reading,
            iov_occasion,
        )?;
        run.cif(vpc)
    })
}

/// A fit's parameters as the R side passes them, for `params_from_fit`.
struct FitParams<'a> {
    theta: &'a [f64],
    omega_flat: &'a [f64],
    omega_dim: i32,
    sigma: &'a [f64],
    omega_iov_flat: &'a [f64],
    omega_iov_dim: i32,
    residual_rho: &'a [f64],
    residual_rho_pairs: &'a [i32],
    mixture_overrides: &'a [f64],
    packed_estimate: &'a [f64],
}

/// What every VPC entry point runs on: the model, the observed population laid
/// out on the right theta layout with its occasions derived, the parameters the
/// replicates are drawn at, and the occasion notes for `simulation_warnings`.
struct VpcRun {
    parsed: ParsedModel,
    population: Population,
    params: ModelParameters,
    notes: OccasionNotes,
}

impl VpcRun {
    /// At the model file's initial values, on the records its `[data_selection]`
    /// keeps (ferx-r #905). A level block's theta layout comes
    /// from this design (ferx-r #370), and a model-file `iov_occasion` rule
    /// derives the occasions (ferx-r #523); see `ferx_rust_predict_survival`.
    fn at_model_file(model_path: &str, data_path: &str) -> std::result::Result<Self, String> {
        let mut parsed = ferx_core::parse_full_model_file(Path::new(model_path))
            .map_err(|e| format!("Error parsing model: {e}"))?;
        let selection = model_file_selection(&parsed)?;
        let mut population = read_vpc_tte_population(&parsed, data_path, selection.as_ref())?;
        bind_design(&mut parsed, model_path, &mut population).map_err(|e| e.refusal(""))?;
        let notes = derive_file_occasions(&parsed, &mut population);
        let params = parsed.model.default_params.clone();
        Ok(VpcRun { parsed, population, params, notes })
    }

    /// At a fit's parameters: the fit's theta layout and occasions (ferx-r #370,
    /// #523), see `ferx_rust_simulate_from_fit`. The replicates are simulations,
    /// so a `[mixture]` model's classes are drawn under the fitted overrides.
    /// The observed curve and the replicates share one population: every
    /// subject in `data`, or the fit's own under `selection = "fit"` (ferx-r
    /// #793).
    #[allow(clippy::too_many_arguments)]
    fn at_fit(
        entry_point: &str,
        model_path: &str,
        data_path: &str,
        fit: FitParams<'_>,
        fit_bindings: &List,
        fit_reading: &List,
        iov_occasion: &str,
    ) -> std::result::Result<Self, String> {
        let mut parsed = ferx_core::parse_full_model_file(Path::new(model_path))
            .map_err(|e| format!("Error parsing model: {e}"))?;
        let reading = fit_reading_from_r(fit_reading)?;
        let fitted = fit_bindings_from_r(fit_bindings)?;
        let (mut population, fingerprint_notes) = read_population_from_fit(
            entry_point,
            &mut parsed,
            model_path,
            data_path,
            &reading,
            &fitted,
            read_vpc_tte_population,
            false,
        )?;
        let notes = derive_fit_occasions(entry_point, &parsed, &mut population, iov_occasion)?
            .after_fingerprint(fingerprint_notes);
        let params = params_from_fit(
            &parsed.model,
            fit.theta,
            fit.omega_flat,
            fit.omega_dim,
            fit.sigma,
            fit.omega_iov_flat,
            fit.omega_iov_dim,
            fit.residual_rho,
            fit.residual_rho_pairs,
            fit.mixture_overrides,
            fit.packed_estimate,
            MixtureClasses::Read,
        )?;
        Ok(VpcRun { parsed, population, params, notes })
    }

    /// Core's `vpc_tte` for a single-event endpoint, `vpc_rtte` for a
    /// repeated-events one (#1886 PR2). Which one is core's own endpoint rule,
    /// read off the endpoint `opts.cmt` names or the model's only TTE endpoint;
    /// an endpoint that does not resolve (no TTE endpoint, several and no `cmt`,
    /// a `cmt` that is not a TTE endpoint) goes to `vpc_tte`, whose refusal says
    /// what is wrong, with or without `max_order` (#754 review, finding 1).
    fn km_or_rtte(
        self,
        opts: ferx_core::VpcTteOptions,
        max_order: i32,
    ) -> std::result::Result<Robj, String> {
        let model = &self.parsed.model;
        let repeated = tte_endpoint_is_repeated(model, opts.cmt);
        if repeated != Some(true) {
            if repeated == Some(false) && max_order > 0 {
                return Err(argument_refusal(
                    "ferx_vpc_tte: `max_order` applies to a repeated-events (RTTE) endpoint; \
                     this one is single-event."
                        .to_string(),
                ));
            }
            let vpc = ferx_core::vpc_tte(model, &self.population, &self.params, &opts)
                .map_err(|e| engine_refusal("Error simulating: ", e))?;
            return Ok(attach_sim_warnings(vpc_tte_to_list(&vpc), self.notes, &vpc));
        }
        let rtte = ferx_core::VpcRtteOptions {
            n_sim: opts.n_sim,
            probs: opts.probs,
            grid: opts.grid,
            censoring: opts.censoring,
            stratify: opts.stratify,
            cmt: opts.cmt,
            max_order: (max_order > 0).then_some(max_order as usize),
            sim: opts.sim,
            // Every field is set today; the spread keeps a field core adds later
            // additive here (ferx-core #529, the CI options-literal check).
            ..Default::default()
        };
        let vpc = ferx_core::vpc_rtte(model, &self.population, &self.params, &rtte)
            .map_err(|e| engine_refusal("Error simulating: ", e))?;
        Ok(attach_sim_warnings(vpc_rtte_to_list(&vpc), self.notes, &vpc))
    }

    /// Core's `vpc_kmmc` (#1886 PR3), with the Kaplan-Meier VPC options `vpc` and
    /// the R arguments; a NaN `level` is the mean. `VpcKmmcOptions` is
    /// `#[non_exhaustive]`: built from `new` and assigned.
    fn kmmc(
        self,
        vpc: ferx_core::VpcTteOptions,
        covariate: &str,
        level: f64,
        min_at_risk: i32,
    ) -> std::result::Result<Robj, String> {
        let mut opts = ferx_core::VpcKmmcOptions::new(covariate);
        opts.vpc = vpc;
        opts.level = (!level.is_nan()).then_some(level);
        opts.min_at_risk = min_at_risk.max(0) as usize;
        let vpc = ferx_core::vpc_kmmc(&self.parsed.model, &self.population, &self.params, &opts)
            .map_err(|e| engine_refusal("Error simulating: ", e))?;
        Ok(attach_sim_warnings(vpc_kmmc_to_list(&vpc), self.notes, &vpc))
    }

    /// Core's `vpc_cif` (#1887), with the Kaplan-Meier VPC options `vpc` minus
    /// its `cmt` (every TTE endpoint is a cause). `VpcCifOptions` is built from
    /// `default()` and assigned field by field, so a field core adds later keeps
    /// its default here (the CI options-literal check).
    fn cif(self, vpc: ferx_core::VpcTteOptions) -> std::result::Result<Robj, String> {
        let mut opts = ferx_core::VpcCifOptions::default();
        opts.n_sim = vpc.n_sim;
        opts.probs = vpc.probs;
        opts.grid = vpc.grid;
        opts.censoring = vpc.censoring;
        opts.stratify = vpc.stratify;
        opts.sim = vpc.sim;
        let vpc = ferx_core::vpc_cif(&self.parsed.model, &self.population, &self.params, &opts)
            .map_err(|e| engine_refusal("Error simulating: ", e))?;
        Ok(attach_sim_warnings(vpc_cif_to_list(&vpc), self.notes, &vpc))
    }
}

/// The kind of the endpoint a TTE VPC checks, the endpoint `cmt` names or else
/// the model's only TTE endpoint: `Some(true)` for a repeated-events one,
/// `Some(false)` for a single-event one, by the endpoint kind core's own
/// `vpc_tte` / `vpc_rtte` check (`TteRecurrence::Repeated`). `None` when that
/// is no TTE endpoint (a `cmt` that names none, no TTE endpoint, several and no
/// `cmt`), which core's `vpc_tte` refuses with the reason.
fn tte_endpoint_is_repeated(model: &CompiledModel, cmt: Option<usize>) -> Option<bool> {
    let tte = model.tte_cmts();
    let c = match (cmt, tte.as_slice()) {
        (Some(c), _) => c,
        (None, [only]) => *only,
        _ => return None,
    };
    match model.endpoints.get(&c) {
        Some(ferx_core::EndpointLikelihood::Tte { recurrence, .. }) => {
            Some(matches!(recurrence, ferx_core::TteRecurrence::Repeated { .. }))
        }
        _ => None,
    }
}

/// The model file's own `[data_selection]`, `None` when it states none: the
/// records a step without a fit reads (ferx-r #905), as `ferx_fit()` does. A
/// from-fit step does not use it: `selection = "all"` reads every record, and
/// `"fit"` replays the fit's recorded selection (`read_fit_population`).
fn model_file_selection(
    parsed: &ParsedModel,
) -> std::result::Result<Option<SelectionFilter>, String> {
    let filter = SelectionFilter::from_opts(
        &parsed.fit_options.ignore_exprs,
        &parsed.fit_options.accept_exprs,
        &parsed.fit_options.ignore_subjects,
    )
    .map_err(|e| format!("Error in [data_selection]: {e}"))?;
    Ok((!filter.is_empty()).then_some(filter))
}

/// Refuse a population a data selection left nothing in, with `ferx_fit()`'s
/// code: the step would return an empty table that looks like a result (ferx-r
/// #905). Nothing is left when the selection removed every subject, or, for a
/// step whose rows are the observations (`needs_observations`), every
/// observation; survival curves and an adaptive run need only subjects. A read
/// without a selection records no exclusions, so it always passes.
fn refuse_empty_selection(
    population: &Population,
    needs_observations: bool,
) -> std::result::Result<(), String> {
    let Some(x) = &population.exclusions else { return Ok(()) };
    let no_subject = population.subjects.is_empty() && !x.excluded_subject_ids.is_empty();
    let no_observation =
        needs_observations && x.n_obs_excluded > 0 && population.n_scored_records() == 0;
    if !(no_subject || no_observation) {
        return Ok(());
    }
    Err(coded_refusal(
        RecordKind::Engine,
        "E_NO_SCORED_OBSERVATIONS",
        format!(
            "Error reading data: the data selection (the model file's `[data_selection]`, or \
             the fit's) leaves nothing to simulate or predict: it removed {} observation \
             row(s), {} dose(s) and {} subject(s) entirely. Check its `ignore` / `accept` \
             clauses. An empty `DV` fails an `accept` condition on `DV`, and a placeholder \
             `DV = 0` meets `ignore = DV < 1`.",
            x.n_obs_excluded,
            x.n_dose_excluded,
            x.excluded_subject_ids.len()
        ),
    ))
}

/// Say which subjects a data selection removed whole. The engine warns about a
/// subject that keeps some of its records and only records one that keeps none
/// (#906 review, F5). `named` holds the subjects `ignore_subjects` lists, which
/// need no message. The note joins the reader's own findings, so it reaches
/// `simulation_warnings` through core's one filter.
fn note_removed_subjects(population: &mut Population, named: &[String]) {
    let Some(x) = &population.exclusions else { return };
    let removed: Vec<&str> = x
        .excluded_subject_ids
        .iter()
        .filter(|id| !named.contains(*id))
        .map(String::as_str)
        .collect();
    if removed.is_empty() {
        return;
    }
    let shown = removed.iter().take(5).copied().collect::<Vec<_>>().join(", ");
    let more = if removed.len() > 5 { ", ..." } else { "" };
    let note = format!(
        "W_SELECTION_SUBJECTS_REMOVED: the data selection removed every record of {} \
         subject(s) ({shown}{more}), so the result does not hold them.",
        removed.len()
    );
    population.warnings.push(note);
}

/// Say why `ferx_predict()` returns no rows: it gives one per continuous
/// observation, and `population` holds none (#906 review, F6).
fn note_nothing_to_predict(population: &mut Population) {
    if population.n_obs() == 0 {
        population.warnings.push(
            "W_NOTHING_TO_PREDICT: the data hold no continuous observation, so ferx_predict() \
             returns no rows. It gives one row per continuous observation."
                .to_string(),
        );
    }
}

/// Say why a simulation returns no rows when `population` holds no record to
/// simulate at, e.g. a doses-only template (#906 review, N2). Read off the
/// output too, so an endpoint the engine simulates without a record is no
/// false alarm; a run left empty for another reason keeps the engine's own
/// message only. It gives no advice: which records to add depends on the
/// endpoint (one per subject for a time to event) and on `selection`.
fn note_nothing_simulated(output: &mut ferx_core::SimulationOutput, population: &Population) {
    if output.results.is_empty() && population.n_scored_records() == 0 {
        output.warnings.push(
            "W_NOTHING_TO_SIMULATE: no observation record was read from the data, so the \
             simulation returns no rows."
                .to_string(),
        );
    }
}

/// A population read without a fit under `selection`, checked and annotated:
/// see `refuse_empty_selection` and `note_removed_subjects`.
fn selected_population(
    mut population: Population,
    selection: Option<&SelectionFilter>,
    needs_observations: bool,
) -> std::result::Result<Population, String> {
    refuse_empty_selection(&population, needs_observations)?;
    if let Some(filter) = selection {
        note_removed_subjects(&mut population, &filter.ignore_subject_ids);
    }
    Ok(population)
}

/// The observed population a survival prediction or a Kaplan-Meier VPC runs
/// on. Unlike simulation's reader, this one reads `DV`: the event / censoring
/// codes are the observed curve. `selection`: see `read_design_population`.
fn read_vpc_tte_population(
    parsed: &ParsedModel,
    data_path: &str,
    selection: Option<&SelectionFilter>,
) -> std::result::Result<Population, String> {
    let iov_col = parsed.fit_options.iov_column.clone();
    ferx_core::api::read_population_for(
        &parsed.model,
        &parsed.covariate_decls,
        data_path,
        None,
        iov_col.as_deref(),
        selection,
        &parsed.column_map,
    )
    .map_err(|e| format!("Error reading data: {e}"))
    .and_then(|(population, _)| selected_population(population, selection, false))
}

/// A design a simulate / predict step runs on, read with simulation's
/// missing-DV policy (ferx-core #957): a `DV = .` sampling row is a design
/// point, since the DV is the column being produced. `MDV=1` still excludes
/// the record. `selection` is `model_file_selection` without a fit; `None`
/// reads every record in `data`.
fn read_design_population(
    parsed: &ParsedModel,
    data_path: &str,
    selection: Option<&SelectionFilter>,
) -> std::result::Result<Population, String> {
    let iov_col = parsed.fit_options.iov_column.clone();
    ferx_core::api::read_population_for_simulation(
        &parsed.model,
        &parsed.covariate_decls,
        data_path,
        None,
        iov_col.as_deref(),
        selection,
        &parsed.column_map,
    )
    .map_err(|e| format!("Error reading data: {e}"))
    .and_then(|(population, _)| selected_population(population, selection, true))
}

/// How a from-fit step reads its data, the `fit_reading` list
/// `.ferx_fit_reading()` builds (ferx-r #793). `fit_rows` is
/// `selection = "fit"`: read the data as the fit read it, with
/// `reader_settings` (`fit$reader_settings`, "" for a fit that records none),
/// replayed whole on the fit's own model file (`model_is_fits`) and as the
/// selection alone on another, then checked against
/// `population_fingerprint` ("" unless the model and data are the fit's own).
/// Otherwise (`selection = "all"`) the step reads every record in `data`, as
/// it always has, and those three fields are unused. Under either selection,
/// `scoring` is `fit$scoring_settings`, whose ODE settings the step integrates
/// at (`sync_fit_ode_solver`, ferx-r #853); `None` for a fit that records none.
struct FitReading {
    fit_rows: bool,
    reader_settings: String,
    model_is_fits: bool,
    population_fingerprint: String,
    scoring: Option<ferx_core::ScoringSettings>,
}

fn fit_reading_from_r(r: &List) -> std::result::Result<FitReading, String> {
    let fields: HashMap<&str, Robj> = r.iter().collect();
    let flag = |name: &str| -> std::result::Result<bool, String> {
        fields
            .get(name)
            .and_then(|v| v.as_bool())
            .ok_or_else(|| format!("internal: `fit_reading${name}` is not TRUE or FALSE"))
    };
    let text = |name: &str| -> std::result::Result<String, String> {
        fields
            .get(name)
            .and_then(|v| v.as_str())
            .map(str::to_string)
            .ok_or_else(|| format!("internal: `fit_reading${name}` is not a string"))
    };
    Ok(FitReading {
        fit_rows: flag("fit_rows")?,
        reader_settings: text("reader_settings")?,
        model_is_fits: flag("model_is_fits")?,
        population_fingerprint: text("population_fingerprint")?,
        scoring: scoring_settings_from_r(
            "from-fit step",
            "fit$scoring_settings",
            fields
                .get("scoring_settings")
                .ok_or("internal: `fit_reading$scoring_settings` is missing")?,
        )?,
    })
}

/// Integrate `parsed` at the ODE settings the fit ran at (ferx-r #853): the
/// six ODE fields of its scoring record, which hold the `ode_abstol` ferx-core
/// scaled to the fit's data (ferx-core #2960) and any `ferx_fit(settings =)`
/// override, neither of which the model file states. A fit that records none
/// (an older bundle) keeps the model file's. After the level bind, which
/// re-parses the model and would drop it; as `ferx_rust_fit` syncs its own.
/// The options come from core's `ScoringSettings::ode_options` (ferx-core
/// #3565), which marks the recorded `ode_abstol` as set, so it wins over the
/// model file's even where it equals the default.
fn sync_fit_ode_solver(parsed: &mut ParsedModel, scoring: Option<&ferx_core::ScoringSettings>) {
    let Some(s) = scoring else { return };
    parsed.model.sync_ode_solver_opts(&s.ode_options(&parsed.fit_options));
}

/// Read `data_path` as the fit read it and place it on the fit's bindings
/// (ferx-r #416 / #526 / #793): the fit's recorded reader settings - the whole
/// record on the fit's own model file (its `iov_column` override too), only
/// the selection on a `model =` override, so that file's `[data]`,
/// `[covariates]` and `iov_column` still decide how it is read - with the
/// fit's missing-DV skip. A fit that records no settings reads with the model
/// file's, `[data_selection]` included; the R side refuses that case when the
/// fit's exclusions show more. The population, bound for any level block, is
/// then checked against the fit's fingerprint (`verify_fit_fingerprint`).
fn read_fit_population(
    entry_point: &str,
    mismatch_prefix: &str,
    parsed: &mut ParsedModel,
    model_path: &str,
    data_path: &str,
    reading: &FitReading,
    fitted: &DataBindings,
) -> std::result::Result<(Population, FingerprintNotes), String> {
    let settings = if reading.reader_settings.is_empty() {
        ferx_core::api::ReaderSettings::from_parsed(parsed)
    } else {
        let recorded: ferx_core::api::ReaderSettings =
            serde_json::from_str(&reading.reader_settings)
                .map_err(|e| format!("{entry_point}: `fit$reader_settings`: {e}"))?;
        if reading.model_is_fits {
            recorded
        } else {
            let mut own = ferx_core::api::ReaderSettings::from_parsed(parsed);
            own.ignore_exprs = recorded.ignore_exprs;
            own.accept_exprs = recorded.accept_exprs;
            own.ignore_subjects = recorded.ignore_subjects;
            own
        }
    };
    let (mut population, _) =
        ferx_core::api::read_population_with(&parsed.model, &settings, data_path)
            .map_err(|e| engine_refusal("Error reading data: ", e))?;

    // Place the design on the fit's theta layout before anything reads theta
    // by position (ferx-r #370); see `bind_design_from_fit`.
    bind_design_from_fit(parsed, model_path, &mut population, fitted)
        .map_err(|e| e.refusal(""))?;
    sync_fit_ode_solver(parsed, reading.scoring.as_ref());

    let notes = verify_fit_fingerprint(
        entry_point,
        mismatch_prefix,
        &reading.population_fingerprint,
        &parsed.model,
        &population,
    )?;
    // On the fit's own data, which the fingerprint marks, the subjects are the
    // fit's and `fit$exclusions` already names the ones it left out.
    if reading.population_fingerprint.is_empty() {
        note_removed_subjects(&mut population, &settings.ignore_subjects);
    }
    Ok((population, notes))
}

/// The population a from-fit step runs on, on the fit's bindings: as the fit
/// read it under `selection = "fit"` (`read_fit_population`, with
/// `"{entry_point}: "` leading a fingerprint refusal), else every record in
/// `data` as `read_all` reads it, the step's own reader (ferx-r #793). A fit
/// selection that leaves nothing is refused; `needs_observations`: see
/// `refuse_empty_selection`.
#[allow(clippy::too_many_arguments)]
fn read_population_from_fit(
    entry_point: &str,
    parsed: &mut ParsedModel,
    model_path: &str,
    data_path: &str,
    reading: &FitReading,
    fitted: &DataBindings,
    read_all: impl FnOnce(
        &ParsedModel,
        &str,
        Option<&SelectionFilter>,
    ) -> std::result::Result<Population, String>,
    needs_observations: bool,
) -> std::result::Result<(Population, FingerprintNotes), String> {
    if reading.fit_rows {
        let prefix = format!("{entry_point}: ");
        let (population, notes) = read_fit_population(
            entry_point, &prefix, parsed, model_path, data_path, reading, fitted,
        )?;
        refuse_empty_selection(&population, needs_observations)?;
        return Ok((population, notes));
    }
    let mut population = read_all(parsed, data_path, None)?;
    bind_design_from_fit(parsed, model_path, &mut population, fitted)
        .map_err(|e| e.refusal(""))?;
    sync_fit_ode_solver(parsed, reading.scoring.as_ref());
    Ok((population, FingerprintNotes::none()))
}

/// `VpcTteOptions` from the R arguments. The R wrapper has already checked
/// the strings; an unknown one here is a glue bug, refused as a call error
/// naming `who`, the R function the glue serves (#778 review, finding 4).
#[allow(clippy::too_many_arguments)]
fn vpc_tte_options(
    who: &str,
    n_sim: i32,
    seed: i32,
    probs: &[f64],
    grid: &str,
    grid_times: Vec<f64>,
    censoring: &str,
    stratify: &str,
    strata_covariate: &str,
    cmt: i32,
    horizon: f64,
) -> std::result::Result<ferx_core::VpcTteOptions, String> {
    let bad = |what: &str, value: &str| {
        argument_refusal(format!("internal: {who} got {what} `{value}`"))
    };
    let probs: [f64; 3] = probs
        .try_into()
        .map_err(|_| bad("a probs vector of length", &probs.len().to_string()))?;
    let grid = match grid {
        "auto" => ferx_core::VpcGrid::Auto,
        "all_steps" => ferx_core::VpcGrid::AllSteps,
        "times" => ferx_core::VpcGrid::Times(grid_times),
        other => return Err(bad("grid", other)),
    };
    let censoring = match censoring {
        "observed" => ferx_core::VpcCensoring::Observed,
        "horizon" => ferx_core::VpcCensoring::Horizon,
        other => return Err(bad("censoring", other)),
    };
    let stratify = match stratify {
        "none" => ferx_core::VpcStratify::None,
        "dose" => ferx_core::VpcStratify::Dose,
        "covariate" => ferx_core::VpcStratify::Covariate(strata_covariate.to_string()),
        other => return Err(bad("strata", other)),
    };
    Ok(ferx_core::VpcTteOptions {
        n_sim: n_sim.max(0) as usize,
        probs,
        grid,
        censoring,
        stratify,
        cmt: (cmt > 0).then_some(cmt as usize),
        sim: ferx_core::SimulateOptions {
            seed: Some(seed as u64),
            horizon: (horizon.is_finite() && horizon > 0.0).then_some(horizon),
            ..Default::default()
        },
    })
}

/// A `TteVpc` as an R list, every number read off core's strata: nothing is
/// re-derived here or in R. A band entry core leaves empty (too few
/// replicates still under follow-up) is `NA`.
fn vpc_tte_to_list(vpc: &ferx_core::TteVpc) -> Robj {
    let strata: Vec<Robj> = vpc
        .strata
        .iter()
        .map(|s| {
            let km = &s.observed;
            let observed = r_data_frame(
                vec![
                    ("time", km.time.clone().into()),
                    ("n_risk", vpc_ints(&km.n_risk).into()),
                    ("n_event", vpc_ints(&km.n_event).into()),
                    ("n_censor", vpc_ints(&km.n_censor).into()),
                    ("surv", km.surv.clone().into()),
                    ("cumhaz", km.cumhaz.clone().into()),
                ],
                km.time.len(),
            );
            let band = vpc_band_frame(VpcBandSlices::new(
                &s.grid, [&s.obs_on_grid, &s.lo, &s.med, &s.hi], &s.n_used,
            ));
            list!(
                label = s.label.clone(),
                value = s.value.map_or_else(|| Robj::from(Rfloat::na()), Robj::from),
                n_subjects = s.n_subjects as i32,
                observed = observed,
                band = band
            )
            .into()
        })
        .collect();
    list!(
        kind = "km",
        cmt = vpc.cmt as i32,
        horizon = vpc.horizon,
        n_sim = vpc.n_sim as i32,
        probs = vpc.probs.to_vec(),
        censoring = vpc_censoring_label(vpc.censoring),
        strata = List::from_values(strata)
    )
    .into()
}

/// The TTE half of `ferx_calc_npde()` (ferx-core #1889): `compute_tte_npde` at
/// the fitted parameters, called as core's `fit()` calls it for `npde_nsim > 0`
/// (no occasion rule, the fit's seed), so the scores equal a fit-time run's.
/// Returns a data frame with one row per scored record in `tte_rows` order
/// (ID as the sdtab numbers it, TIME as written, CMT, NPDE), or NULL for a
/// model with no TTE endpoint, and `notes` with what the fit would add to its
/// warnings: the reference replicates' failed solves, or `W_NPDE_TTE_SKIPPED`
/// in core's words for an input the score refuses (repeated events, competing
/// risks, left truncation, interval censoring), whose rows stay blank.
fn tte_npde_table(
    model: &CompiledModel,
    population: &Population,
    params: &ModelParameters,
    nsim: i32,
    seed: Option<u64>,
    mut notes: Vec<String>,
) -> (Robj, Vec<String>) {
    if model.tte_cmts().is_empty() {
        return (().into(), notes);
    }
    match ferx_core::stats::npde::compute_tte_npde(
        model,
        population,
        params,
        nsim as usize,
        seed,
        None,
    ) {
        Ok((per_subject, warnings)) => {
            let (mut id, mut time, mut cmt, mut npde) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
            for (subject, scores) in population.subjects.iter().zip(&per_subject) {
                for s in scores {
                    id.push(subject.id.as_str());
                    time.push(s.time);
                    cmt.push(s.cmt as i32);
                    npde.push(s.npde);
                }
            }
            // core's `fit_time_warnings` (crate-private): a failed event-time solve
            // is worth a line; a degenerate hazard draw is what a cure fraction
            // legitimately gives, so the fit drops it.
            const SOLVE_FAILED: &str = "W_TTE_SOLVE_FAILED: ";
            notes.extend(warnings.into_iter().filter_map(|w| {
                w.strip_prefix(SOLVE_FAILED).map(|rest| {
                    format!(
                        "{SOLVE_FAILED}in the npde reference replicates of the time-to-event \
                         records, where a failed solve counts as \"no event\": {rest}"
                    )
                })
            }));
            let n = id.len();
            let table = r_data_frame(
                vec![("ID", subject_id_column(id)), ("TIME", time.into()), ("CMT", cmt.into()), ("NPDE", npde.into())],
                n,
            );
            (table, notes)
        }
        Err(why) => {
            notes.push(format!(
                "W_NPDE_TTE_SKIPPED: the time-to-event records were not scored, so the NPDE / \
                 NPD cells of their rows are blank. Every other row is scored as usual. \
                 Reason: {why}"
            ));
            (().into(), notes)
        }
    }
}

/// The R spelling of a VPC's replicate censoring.
fn vpc_censoring_label(c: ferx_core::VpcCensoring) -> &'static str {
    match c {
        ferx_core::VpcCensoring::Observed => "observed",
        ferx_core::VpcCensoring::Horizon => "horizon",
    }
}

/// A band entry core leaves empty (too few replicate curves defined) is `NA`.
fn vpc_na_opt(v: &[Option<f64>]) -> Doubles {
    v.iter().map(|x| x.map_or_else(Rfloat::na, Rfloat::from)).collect()
}

fn vpc_ints(v: &[usize]) -> Vec<i32> {
    v.iter().map(|&n| n as i32).collect()
}

/// One VPC band as core holds it: the grid, the observed curve read there and
/// the band's limits, all parallel to `time`.
struct VpcBandSlices<'a> {
    time: &'a [f64],
    obs: &'a [Option<f64>],
    lo: &'a [Option<f64>],
    med: &'a [Option<f64>],
    hi: &'a [Option<f64>],
    n_used: &'a [usize],
}

impl<'a> VpcBandSlices<'a> {
    /// The grid, the four NA-able series `[obs, lo, med, hi]`, then `n_used`.
    fn new(time: &'a [f64], [obs, lo, med, hi]: [&'a [Option<f64>]; 4], n_used: &'a [usize]) -> Self {
        VpcBandSlices { time, obs, lo, med, hi, n_used }
    }
}

/// The band columns every VPC returns after its own leading ones: `time`,
/// `obs`, `lo`, `med`, `hi`, `n_used`, an empty entry being `NA`.
fn vpc_band_columns(b: VpcBandSlices<'_>) -> [(&'static str, Robj); 6] {
    [
        ("time", b.time.to_vec().into()),
        ("obs", vpc_na_opt(b.obs).into()),
        ("lo", vpc_na_opt(b.lo).into()),
        ("med", vpc_na_opt(b.med).into()),
        ("hi", vpc_na_opt(b.hi).into()),
        ("n_used", vpc_ints(b.n_used).into()),
    ]
}

/// A band as the R data frame every VPC returns.
fn vpc_band_frame(b: VpcBandSlices<'_>) -> Robj {
    let n = b.time.len();
    r_data_frame(vpc_band_columns(b).into(), n)
}

/// Several bands stacked long, each row led by its band's integer `key`
/// column (`order` for RTTE event orders, `cmt` for competing-risks causes),
/// then the columns of `vpc_band_frame`.
fn vpc_long_band<'a>(key: &str, parts: impl IntoIterator<Item = (i32, VpcBandSlices<'a>)>) -> Robj {
    let (mut keys, mut time, mut n_used) = (Vec::new(), Vec::new(), Vec::new());
    let (mut obs, mut lo, mut med, mut hi) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for (k, b) in parts {
        keys.extend(std::iter::repeat_n(k, b.time.len()));
        time.extend_from_slice(b.time);
        obs.extend_from_slice(b.obs);
        lo.extend_from_slice(b.lo);
        med.extend_from_slice(b.med);
        hi.extend_from_slice(b.hi);
        n_used.extend_from_slice(b.n_used);
    }
    let n = time.len();
    let mut columns = vec![(key, Robj::from(keys))];
    columns.extend(vpc_band_columns(VpcBandSlices::new(&time, [&obs, &lo, &med, &hi], &n_used)));
    r_data_frame(columns, n)
}

/// An `RtteVpc` (ferx-core #1886 PR2) as an R list, every number read off core's
/// strata. Per stratum: the mean cumulative function (`mcf`, its observed curve,
/// and `mcf_band`), then each family of curves by event order as long tables with
/// an `order` column: `absolute` / `absolute_band` (orders `1..=max_order`) and
/// `gap` / `gap_band` (orders `2..=max_order`), and `orders`, one row per
/// (family, order) with the observed subjects in it.
fn vpc_rtte_to_list(vpc: &ferx_core::RtteVpc) -> Robj {
    let curves = |bands: &[ferx_core::RtteOrderBand]| -> (Robj, Robj) {
        let mut o = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for band in bands {
            let km = &band.observed;
            o.0.extend(std::iter::repeat_n(band.order as i32, km.time.len()));
            o.1.extend_from_slice(&km.time);
            o.2.extend_from_slice(&km.n_risk);
            o.3.extend_from_slice(&km.n_event);
            o.4.extend_from_slice(&km.n_censor);
            o.5.extend_from_slice(&km.surv);
        }
        let n = o.1.len();
        let observed = r_data_frame(
            vec![
                ("order", o.0.into()),
                ("time", o.1.into()),
                ("n_risk", vpc_ints(&o.2).into()),
                ("n_event", vpc_ints(&o.3).into()),
                ("n_censor", vpc_ints(&o.4).into()),
                ("surv", o.5.into()),
            ],
            n,
        );
        let band = vpc_long_band(
            "order",
            bands.iter().map(|b| {
                let slices = VpcBandSlices::new(&b.grid, [&b.obs_on_grid, &b.lo, &b.med, &b.hi], &b.n_used);
                (b.order as i32, slices)
            }),
        );
        (observed, band)
    };
    let strata: Vec<Robj> = vpc
        .strata
        .iter()
        .map(|s| {
            let m = &s.mcf;
            let mcf = r_data_frame(
                vec![
                    ("time", m.observed.time.clone().into()),
                    ("n_risk", vpc_ints(&m.observed.n_risk).into()),
                    ("n_event", vpc_ints(&m.observed.n_event).into()),
                    ("mcf", m.observed.mcf.clone().into()),
                ],
                m.observed.time.len(),
            );
            let mcf_band = vpc_band_frame(VpcBandSlices::new(
                &m.grid, [&m.obs_on_grid, &m.lo, &m.med, &m.hi], &m.n_used,
            ));
            let (absolute, absolute_band) = curves(&s.absolute);
            let (gap, gap_band) = curves(&s.gap);
            let fam = |name: &str, n: usize| std::iter::repeat_n(name.to_string(), n);
            let both = || s.absolute.iter().chain(&s.gap);
            let orders = r_data_frame(
                vec![
                    (
                        "clock",
                        fam("absolute", s.absolute.len())
                            .chain(fam("gap", s.gap.len()))
                            .collect::<Vec<String>>()
                            .into(),
                    ),
                    ("order", both().map(|b| b.order as i32).collect::<Vec<i32>>().into()),
                    ("n_subjects", both().map(|b| b.n_subjects as i32).collect::<Vec<i32>>().into()),
                ],
                s.absolute.len() + s.gap.len(),
            );
            list!(
                label = s.label.clone(),
                value = s.value.map_or_else(|| Robj::from(Rfloat::na()), Robj::from),
                n_subjects = s.n_subjects as i32,
                mcf = mcf,
                mcf_band = mcf_band,
                absolute = absolute,
                absolute_band = absolute_band,
                gap = gap,
                gap_band = gap_band,
                orders = orders
            )
            .into()
        })
        .collect();
    list!(
        kind = "rtte",
        cmt = vpc.cmt as i32,
        horizon = vpc.horizon,
        n_sim = vpc.n_sim as i32,
        probs = vpc.probs.to_vec(),
        censoring = vpc_censoring_label(vpc.censoring),
        max_order = vpc.max_order as i32,
        strata = List::from_values(strata)
    )
    .into()
}

/// A `KmmcVpc` (ferx-core #1886 PR3) as an R list, every number read off core's
/// strata: per stratum the observed Kaplan-Meier mean covariate curve, one row
/// per row of the stratum's Kaplan-Meier curve, and the band on the grid.
fn vpc_kmmc_to_list(vpc: &ferx_core::KmmcVpc) -> Robj {
    let strata: Vec<Robj> = vpc
        .strata
        .iter()
        .map(|s| {
            let c = &s.observed;
            let observed = r_data_frame(
                vec![
                    ("time", c.time.clone().into()),
                    ("n_risk", vpc_ints(&c.n_risk).into()),
                    ("n_event", vpc_ints(&c.n_event).into()),
                    ("n_censor", vpc_ints(&c.n_censor).into()),
                    ("mean", c.mean.clone().into()),
                ],
                c.time.len(),
            );
            let band = vpc_band_frame(VpcBandSlices::new(
                &s.grid, [&s.obs_on_grid, &s.lo, &s.med, &s.hi], &s.n_used,
            ));
            list!(
                label = s.label.clone(),
                value = s.value.map_or_else(|| Robj::from(Rfloat::na()), Robj::from),
                n_subjects = s.n_subjects as i32,
                observed = observed,
                band = band
            )
            .into()
        })
        .collect();
    list!(
        cmt = vpc.cmt as i32,
        covariate = vpc.covariate.clone(),
        level = vpc.level.map_or_else(|| Robj::from(Rfloat::na()), Robj::from),
        horizon = vpc.horizon,
        n_sim = vpc.n_sim as i32,
        probs = vpc.probs.to_vec(),
        min_at_risk = vpc.min_at_risk as i32,
        censoring = vpc_censoring_label(vpc.censoring),
        strata = List::from_values(strata)
    )
    .into()
}

/// A `CifVpc` (ferx-core #1887) as an R list, every number read off core's
/// strata. Per stratum: `observed`, one row per row of the observed all-cause
/// Kaplan-Meier curve (`time`, `n_risk`, `n_event`, `n_censor`, `surv`, then
/// `cif_<cmt>` and `n_event_<cmt>` per cause, in `cmts` order); `band`, the
/// causes' bands stacked long with a `cmt` column; and `survival_band`, the
/// all-cause survival band. Both bands are on the stratum's grid.
fn vpc_cif_to_list(vpc: &ferx_core::CifVpc) -> Robj {
    let strata: Vec<Robj> = vpc
        .strata
        .iter()
        .map(|s| {
            let c = &s.observed;
            let km = &c.all_cause;
            let mut cols: Vec<(String, Robj)> = vec![
                ("time".into(), km.time.clone().into()),
                ("n_risk".into(), vpc_ints(&km.n_risk).into()),
                ("n_event".into(), vpc_ints(&km.n_event).into()),
                ("n_censor".into(), vpc_ints(&km.n_censor).into()),
                ("surv".into(), km.surv.clone().into()),
            ];
            for (k, cmt) in vpc.cmts.iter().enumerate() {
                cols.push((format!("cif_{cmt}"), c.cif[k].clone().into()));
            }
            for (k, cmt) in vpc.cmts.iter().enumerate() {
                cols.push((format!("n_event_{cmt}"), vpc_ints(&c.n_event[k]).into()));
            }
            // One column per cause, so the names are only known at run time.
            let observed = finish_df(
                cols.iter().map(|(n, v)| (n.as_str(), v.clone())).collect(),
                km.time.len(),
            );

            fn slices<'a>(grid: &'a [f64], b: &'a ferx_core::CifVpcBand) -> VpcBandSlices<'a> {
                VpcBandSlices::new(grid, [&b.obs_on_grid, &b.lo, &b.med, &b.hi], &b.n_used)
            }
            let band = vpc_long_band(
                "cmt",
                s.causes.iter().map(|c| (c.cmt as i32, slices(&s.grid, &c.band))),
            );
            let survival_band = vpc_band_frame(slices(&s.grid, &s.survival));
            list!(
                label = s.label.clone(),
                value = s.value.map_or_else(|| Robj::from(Rfloat::na()), Robj::from),
                n_subjects = s.n_subjects as i32,
                observed = observed,
                band = band,
                survival_band = survival_band
            )
            .into()
        })
        .collect();
    list!(
        kind = "cif",
        cmts = vpc.cmts.iter().map(|&c| c as i32).collect::<Vec<i32>>(),
        horizon = vpc.horizon,
        n_sim = vpc.n_sim as i32,
        probs = vpc.probs.to_vec(),
        censoring = vpc_censoring_label(vpc.censoring),
        strata = List::from_values(strata)
    )
    .into()
}

/// Simulation-based NPDE / NPD diagnostics from fitted parameters.
///
/// Recomputes the Normalized Prediction Distribution Errors (NPDE, decorrelated
/// within subject) and Normalized Prediction Discrepancies (NPD) post-hoc, so a
/// fit produced without `npde_nsim` can still get them without re-fitting.
///
/// @param model_path Path to .ferx model file
/// @param data_path Path to NONMEM-format CSV
/// @param theta Fitted theta vector
/// @param omega_flat Row-major flattened omega matrix
/// @param omega_dim Side length of the omega matrix
/// @param sigma Fitted sigma vector
/// @param omega_iov_flat Row-major flattened fitted IOV (kappa) omega matrix;
///   empty when the model declares no `kappa`.
/// @param omega_iov_dim Side length of the IOV omega matrix; 0 when no IOV.
/// @param mixture_overrides `fit$mixture_overrides`, a `[mixture]` fit's
///   fitted per-class Omega/Sigma override values (ferx-core #1765); empty
///   when the fit carries none. Each class is rebuilt from the fitted base
///   Omega/Sigma plus these (ferx-r #672).
/// @param packed_estimate `fit$packed_estimate`, the optimizer's packed
///   estimate (empty when the fit carries none). Read only for a `[mixture]`
///   fit that records no `mixture_overrides`, whose override values it holds
///   (ferx-core #1765; ferx-r #675).
/// @param fit_reading How the data are read, from `.ferx_fit_reading()`
///   (ferx-r #793): always as the fit read them, so `fit_rows` must be TRUE.
///   `reader_settings` is `fit$reader_settings` as JSON ("" when the fit
///   records none: read with the model file's `[data_selection]`);
///   `model_is_fits` TRUE replays the whole record on the fit's own model
///   file, FALSE (a `model =` override) only its selection, on that file's own
///   reader settings; `population_fingerprint` is `fit$population_fingerprint`
///   when the model and the data are the fit's own, else "": the re-read
///   population is verified against it (ferx-core #1814).
/// @param iov_occasion `fit$iov_occasion`, the IOV occasion rule the fit ran
///   under; "" when the fit records none (the model file's `[fit_options]` rule
///   is used then). A `dose` / `time(...)` rule derives the occasion labels the
///   kappa reference draw needs (ferx-core #1980).
/// @param nsim Number of Monte-Carlo replicates per subject
/// @param seed RNG seed; pass -1 for the engine default
/// @param match_method Propensity-score matching of the reference distribution's
///   etas to the subjects' posthoc etas (ferx-core #3388): "none" (off),
///   "optimal", "nearest" or "rank", as for `ferx_rust_simulate`. Applies to the
///   Gaussian NPDE/NPD/EPRED/PWRES, not the time-to-event NPDE.
/// @param bloq_method The LOQ method the fit scored (`fit$bloq_method_label`):
///   "drop" or "m3", or "" to keep the model file's
/// @return Data frame with ID, TIME, NPDE, NPD, EPRED, EWRES, PWRES columns, and an
///   `npde_notes` character attribute (the fingerprint check's notes, then the
///   engine's NPDE warnings)
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_npde_from_fit(
    model_path: &str,
    data_path: &str,
    theta: Vec<f64>,
    omega_flat: Vec<f64>,
    omega_dim: i32,
    sigma: Vec<f64>,
    omega_iov_flat: Vec<f64>,
    omega_iov_dim: i32,
    residual_rho: Vec<f64>,
    residual_rho_pairs: Vec<i32>,
    mixture_overrides: Vec<f64>,
    packed_estimate: Vec<f64>,
    fit_bindings: List,
    fit_reading: List,
    iov_occasion: &str,
    nsim: i32,
    seed: i32,
    match_method: &str,
    bloq_method: &str,
) -> Robj {
    entry(move || {
        if nsim <= 0 {
            return Err("npde error: nsim must be a positive integer".to_string());
        }
        let match_method = parse_match_method(match_method)?;
        let iov_rule = iov_occasion_from_r("ferx_calc_npde", iov_occasion)?;

        let mut parsed = match ferx_core::parse_full_model_file(Path::new(model_path)) {
            Ok(p) => p,
            Err(e) => return Err(format!("Error parsing model: {e}")),
        };
        // Read the rows the fit was computed on, or the NPDE decorrelation runs
        // over a different per-subject observation set than the fit and
        // silently disagrees with a fit-time `npde_nsim` run: the fit's own
        // reading, `read_fit_population` (ferx-r #416 / #526 / #793), with a
        // selection passed through `ferx_fit(ignore =, accept =, ignore_ids =)`
        // as well as the file's, then verified against the fit's fingerprint
        // (ferx-core #1814) on its own model and data. R's row/ID/TIME alignment
        // check in `.ferx_attach_npde()` stays the backstop for the other cases.
        let reading = fit_reading_from_r(&fit_reading)?;
        if !reading.fit_rows {
            return Err("internal: ferx_calc_npde always reads the data as the fit read it \
                        (`fit_reading$fit_rows` must be TRUE)"
                .to_string());
        }
        let fitted = fit_bindings_from_r(&fit_bindings)?;
        let (mut population, fingerprint_notes) = read_fit_population(
            "ferx_calc_npde",
            "npde error: ",
            &mut parsed,
            model_path,
            data_path,
            &reading,
            &fitted,
        )?;
        // The occasions the fit derived, under its own rule (ferx-r #523); see
        // `derive_fit_occasions`. After the check, which is of the population as
        // read: a fingerprint of a fit with derived occasions leaves them out.
        let occasion_notes =
            derive_fit_occasions("ferx_calc_npde", &parsed, &mut population, iov_occasion)?;
        let mut notes = occasion_notes.after_fingerprint(fingerprint_notes).into_vec();

        let params = match params_from_fit(
            &parsed.model,
            &theta,
            &omega_flat,
            omega_dim,
            &sigma,
            &omega_iov_flat,
            omega_iov_dim,
            &residual_rho,
            &residual_rho_pairs,
            &mixture_overrides,
            &packed_estimate,
            MixtureClasses::Read,
        ) {
            Ok(p) => p,
            Err(e) => return Err(e),
        };

        // The LOQ method the fit scored, which a `ferx_fit(bloq_method =)`
        // override sets apart from the model file's (ferx-r #855): without it, an
        // m3 fit of a file stating none scores its censored rows under `drop`,
        // and none of its subjects is left without an NPDE. Set on this call's
        // own model rather than armed (`arm_bloq_override`), since the override
        // is per thread and the engine pool's workers would not see it.
        match bloq_method {
            "" => {}
            "m3" => parsed.model.bloq_method = BloqMethod::M3,
            "drop" => parsed.model.bloq_method = BloqMethod::Drop,
            other => {
                return Err(format!(
                    "internal: unknown fit bloq_method '{other}' (expected \"drop\", \"m3\" or \"\")"
                ))
            }
        }

        let seed_opt = if seed < 0 { None } else { Some(seed as u64) };
        // The `_diag` variant, so the warnings a fit with `npde_nsim > 0` raises
        // reach this step too: the subjects left without an NPDE
        // (`W_NPDE_CENSORED_SUBJECTS`, `W_NPDE_RANK_DEFICIENT`, ferx-core #3573),
        // `W_IOV_NO_OCCASIONS` and `W_SIMULATED_FLIP_FLOP`.
        let (per_subject, npde_warnings) = ferx_core::stats::npde::compute_npde_npd_diag(
            &parsed.model,
            &population,
            &params,
            nsim as usize,
            seed_opt,
            // The fit's occasion rule, else the model file's: a `dose` /
            // `time(...)` rule labels the occasions the kappa draw needs, as
            // `fit()` does on its own copy (ferx-core #1980).
            Some(iov_rule.as_ref().unwrap_or(&parsed.fit_options.iov_occasion)),
            match_method,
        )
        // A categorical covariate value outside the model's levels is refused
        // (`E_COV_LEVEL_UNKNOWN`'s message, ferx-core #1740) rather than scored as
        // the reference level.
        .map_err(|e| engine_refusal("npde error: ", e))?;
        notes.extend(npde_warnings);

        // Flatten per-subject NPDE/NPD back to one row per observation. ID and TIME
        // are emitted as `fit$sdtab` holds them - the subject's ID text (#786) and
        // the raw data TIME - so the R side can align this table to `fit$sdtab`
        // positionally and assert per-row ID/TIME agreement rather than re-joining.
        let mut id: Vec<&str> = Vec::new();
        let mut time: Vec<f64> = Vec::new();
        let mut npde: Vec<f64> = Vec::new();
        let mut npd: Vec<f64> = Vec::new();
        // The same simulation's replicate mean and population-weighted residual
        // (ferx-core #2871): EPRED, and PWRES under its NONMEM name EWRES too.
        let mut epred: Vec<f64> = Vec::new();
        let mut pwres: Vec<f64> = Vec::new();
        for (subj, sn) in population.subjects.iter().zip(per_subject.iter()) {
            for j in 0..subj.observations.len() {
                id.push(subj.id.as_str());
                time.push(
                    subj.obs_raw_times
                        .get(j)
                        .copied()
                        .unwrap_or(subj.obs_times[j]),
                );
                npde.push(sn.npde.get(j).copied().unwrap_or(f64::NAN));
                npd.push(sn.npd.get(j).copied().unwrap_or(f64::NAN));
                epred.push(sn.epred.get(j).copied().unwrap_or(f64::NAN));
                pwres.push(sn.pwres.get(j).copied().unwrap_or(f64::NAN));
            }
        }

        let ewres = pwres.clone();
        let n = id.len();
        let mut df: Robj = r_data_frame(
            vec![
                ("ID", subject_id_column(id)),
                ("TIME", time.into()),
                ("NPDE", npde.into()),
                ("NPD", npd.into()),
                ("EPRED", epred.into()),
                ("EWRES", ewres.into()),
                ("PWRES", pwres.into()),
            ],
            n,
        );
        // The single-event time-to-event records' npde (ferx-core #1889), as a fit
        // with `npde_nsim > 0` computes it: same call, same seed, so the scores
        // reproduce the fit's.
        let (tte, notes) = tte_npde_table(&parsed.model, &population, &params, nsim, seed_opt, notes);
        df.set_attrib("npde_notes", notes)
            .map_err(|e| format!("internal: {e}"))?;
        df.set_attrib("tte_npde", tte)
            .map_err(|e| format!("internal: {e}"))?;
        Ok(df)
    })
}

// ---------------------------------------------------------------------------
//  Theta level blocks (ferx-r #370)
// ---------------------------------------------------------------------------
//
// A `theta NAME[COL, ...]` block has one theta per observed combination of the
// columns, so its theta layout is fixed by the data it is bound to. The rule:
// the fit binds against its own data with `bind_theta_levels`; every later use
// of that fit binds the design against the fit's layout with `bind_from_fit`,
// so a theta is never read at a position the fit did not give it; a use without
// a fit binds the design's own levels. Every bind re-parses `parsed.model`, so
// it runs before any stamp on the model.
//
// A `[covariate_model]` relation with a symbolic centre (`center = median`)
// follows the same rule (ferx-r #412): the fit resolves it on its own data
// with `bind_covariate_stats`, and every later use takes the fit's statistics
// through the same `bind_from_fit`, never the design's.
//
// The fit's bindings travel to R as `fit$theta_levels` (one row per level) and
// `fit$covariate_stats` (one row per covariate), and come back as the one
// `fit_bindings` list `fit_bindings_from_r` decodes. SIR and the
// standalone covariance step, which take no population here, hand them to the
// engine in the skeleton `FitResult`'s `data_bindings` instead, the slot
// ferx-core's own `fit()` records them in (FeRx-NLME/ferx-core#1621).

/// A private copy of the data bytes `ferx_rust_fit` read, for core's
/// path-only reader (ferx-r #585): the population is parsed from exactly the
/// bytes `data_hash` names, whatever happens to the user's file meanwhile.
/// The copy is of a dataset the user may keep owner-only, so it goes in R's
/// session temporary directory (`tempdir()`: created 0700, removed when R
/// exits, so a crash leaves nothing readable by others behind), created with
/// `create_new` under a per-process name, owner-only (0600) on Unix, and is
/// removed on drop.
struct StagedData {
    path: std::path::PathBuf,
}

impl StagedData {
    fn write(bytes: &[u8]) -> std::result::Result<Self, String> {
        use std::io::Write;
        use std::sync::atomic::{AtomicU64, Ordering};
        static SEQ: AtomicU64 = AtomicU64::new(0);
        let dir = r_session_tempdir();
        for _ in 0..100 {
            let nanos = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.subsec_nanos())
                .unwrap_or(0);
            let path = dir.join(format!(
                "ferx-data-{}-{}-{nanos}.csv",
                std::process::id(),
                SEQ.fetch_add(1, Ordering::Relaxed)
            ));
            let mut options = std::fs::OpenOptions::new();
            options.write(true).create_new(true);
            #[cfg(unix)]
            {
                use std::os::unix::fs::OpenOptionsExt;
                options.mode(0o600);
            }
            let mut file = match options.open(&path) {
                Ok(file) => file,
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => {
                    return Err(format!(
                        "cannot stage the data in `{}`: {e}",
                        dir.display()
                    ))
                }
            };
            let staged = StagedData { path };
            file.write_all(bytes)
                .and_then(|()| file.flush())
                .map_err(|e| format!("cannot stage the data in `{}`: {e}", dir.display()))?;
            return Ok(staged);
        }
        Err(format!("cannot stage the data in `{}`: no free name", dir.display()))
    }

    fn path(&self) -> &str {
        // `tempdir()` and the name are both valid UTF-8 on every platform R
        // runs on; a lossy conversion would name a different file, so fall
        // back to the empty path (the read then fails loudly).
        self.path.to_str().unwrap_or("")
    }
}

/// R's per-session temporary directory, falling back to the system one only
/// if R cannot be asked (never expected: the glue runs on R's thread).
fn r_session_tempdir() -> std::path::PathBuf {
    eval_string("base::tempdir()")
        .ok()
        .and_then(|dir| dir.as_str().map(std::path::PathBuf::from))
        .unwrap_or_else(std::env::temp_dir)
}

/// Stage `bytes` exactly as `ferx_rust_fit` stages the data it read, and
/// report the staged copy while it exists: its path, its Unix permission bits
/// (`NA` elsewhere) and its bytes. The copy is removed before this returns.
/// For the tests of ferx-r #585 only.
///
/// @param bytes A raw vector.
/// @return A list with `path`, `mode` and `bytes`.
/// @export
#[extendr]
fn ferx_rust_stage_data_probe(bytes: Raw) -> List {
    entry(move || {
        let staged = StagedData::write(bytes.as_slice())?;
        let meta = std::fs::metadata(&staged.path).map_err(|e| e.to_string())?;
        #[cfg(unix)]
        let mode = {
            use std::os::unix::fs::PermissionsExt;
            Some((meta.permissions().mode() & 0o777) as i32)
        };
        #[cfg(not(unix))]
        let mode: Option<i32> = {
            let _ = meta;
            None
        };
        let read = std::fs::read(&staged.path).map_err(|e| e.to_string())?;
        Ok(list!(
            path = staged.path().to_string(),
            mode = mode,
            bytes = Raw::from_bytes(&read)
        ))
    })
}

impl Drop for StagedData {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.path);
    }
}

/// The model text a bind re-parses: read when the model declares something
/// data-derived (`bind_design`) and on every from-fit bind that holds a
/// population (`from_fit_model_text`). SIR and the standalone covariance step
/// take theirs from their one hash-checked read instead (`read_fit_model`).
fn level_model_text(model_path: &str) -> std::result::Result<String, String> {
    std::fs::read_to_string(model_path).map_err(|e| {
        format!(
            "cannot re-read the model file `{model_path}` to bind it to the fit's data-derived \
             bindings: {e}"
        )
    })
}

fn declares_level_blocks(parsed: &ParsedModel) -> bool {
    !parsed.model.theta_blocks().level_blocks().is_empty()
}

fn level_block_names(model: &CompiledModel) -> String {
    model
        .theta_blocks()
        .level_blocks()
        .iter()
        .map(|d| format!("`{}`", d.name()))
        .collect::<Vec<_>>()
        .join(", ")
}

/// True when the model's `[covariate_model]` states a statistic symbolically
/// (`center = median`, `ref = mode`, `levels = auto`) that no data has
/// resolved yet.
fn needs_covariate_stats(parsed: &ParsedModel) -> bool {
    parsed
        .model
        .covariate_model
        .as_ref()
        .is_some_and(|spec| !spec.unresolved().is_empty())
}

/// A failure of the bind helpers below: the engine's own refusal, kept as the
/// `EngineError` core returned so its code reaches R, or a glue-side one (the
/// model file read, the from-fit prologue's unbound-level refusal), which has
/// no code. Core has no `From<String>` for `EngineError` any more (ferx-core
/// #1775), so the two are kept apart here rather than folded into one.
enum BindError {
    Engine(ferx_core::EngineError),
    Glue(String),
}

impl From<ferx_core::EngineError> for BindError {
    fn from(e: ferx_core::EngineError) -> Self {
        BindError::Engine(e)
    }
}

impl From<String> for BindError {
    fn from(s: String) -> Self {
        BindError::Glue(s)
    }
}

impl std::fmt::Display for BindError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            BindError::Engine(e) => e.fmt(f),
            BindError::Glue(s) => f.write_str(s),
        }
    }
}

impl BindError {
    /// The text the entry point raises: `engine_refusal` for the engine's
    /// refusal, which records its code; a glue failure, prefixed the same way,
    /// records none.
    fn refusal(self, prefix: &str) -> String {
        match self {
            BindError::Engine(e) => engine_refusal(prefix, e),
            BindError::Glue(s) => format!("{prefix}{s}"),
        }
    }
}

/// Bind a design's own data-derived bindings, for a fit and for a use without
/// a fit: the theta level blocks, then the `[covariate_model]` statistics
/// (ferx-r #412), in the order core's own `fit()` / `prepare_run` bind them.
/// Each re-parses with the other's bindings kept. A no-op, and no file read,
/// on a model that declares neither. The engine's refusal is passed through
/// unprefixed: neither stage prefix applies, and either would let
/// `.ferx_engine_call()`'s single-error fallback attach an unrelated code.
/// It stays the `EngineError` core returned (ferx-core #1791), so the caller's
/// `engine_refusal` hands R its `E_THETA_LEVEL_BINDING` /
/// `E_COVARIATE_STATS_BINDING`; the three binders below return it the same way.
fn bind_design(
    parsed: &mut ParsedModel,
    model_path: &str,
    population: &mut Population,
) -> std::result::Result<(), BindError> {
    if !declares_level_blocks(parsed) && !needs_covariate_stats(parsed) {
        return Ok(());
    }
    let model_text = level_model_text(model_path)?;
    bind_design_text(parsed, &model_text, population)
}

/// [`bind_design`] on model text already read: `ferx_rust_fit` binds the text
/// of the one read it parsed and hashes (`ModelSource`, ferx-r #577) instead of
/// reading the file again.
fn bind_design_text(
    parsed: &mut ParsedModel,
    model_text: &str,
    population: &mut Population,
) -> std::result::Result<(), BindError> {
    if !declares_level_blocks(parsed) && !needs_covariate_stats(parsed) {
        return Ok(());
    }
    ferx_core::api::bind_theta_levels(parsed, model_text, population)?;
    Ok(ferx_core::api::bind_covariate_stats(parsed, model_text, population)?)
}

/// The prologue of a from-fit bind that holds a population (predict, simulate,
/// npde; ferx-r #487): a from-fit bind always reaches core with the fit's whole
/// `DataBindings`, so core decides every refusal but one. R keeps exactly one
/// cell, `refuse_unbound_levels`: a model that declares a level block paired
/// with a fit whose level bindings are empty gets `no_fit_levels_error`,
/// byte-identical on every from-fit path (these three, and SIR and covariance,
/// which call the cell from `bind_layout_from_fit` after their hash-checked
/// read), rather than core's generic "this fit carries no data-derived
/// bindings". Everything else - a symbolic `[covariate_model]` centre with no
/// statistics (ferx-core #1686), bindings for a block or covariate the model
/// does not have - is core's text, passed through unprefixed. Returns the model
/// text the bind re-parses.
fn from_fit_model_text(
    parsed: &ParsedModel,
    model_path: &str,
    fitted: &DataBindings,
) -> std::result::Result<String, String> {
    refuse_unbound_levels(parsed, fitted)?;
    level_model_text(model_path)
}

/// The one cell of the from-fit prologue R decides itself; see
/// `from_fit_model_text`.
fn refuse_unbound_levels(
    parsed: &ParsedModel,
    fitted: &DataBindings,
) -> std::result::Result<(), String> {
    if fitted.levels.is_empty() && declares_level_blocks(parsed) {
        return Err(no_fit_levels_error(&parsed.model));
    }
    Ok(())
}

/// The one from-fit binder: places a design on the data-derived bindings a fit
/// was made with (its theta level layout and its `[covariate_model]`
/// statistics), before anything reads the fit's theta by position. Core's
/// `bind_from_fit`; a no-op without a re-parse on a model that declares nothing
/// data-derived when the fit carries nothing. A design level the fit never
/// observed is refused there, naming every such label.
fn bind_design_from_fit(
    parsed: &mut ParsedModel,
    model_path: &str,
    population: &mut Population,
    fitted: &DataBindings,
) -> std::result::Result<(), BindError> {
    let model_text = from_fit_model_text(parsed, model_path, fitted)?;
    Ok(ferx_core::api::bind_from_fit(parsed, &model_text, population, fitted)?)
}

/// Read the model file SIR and the standalone covariance step run against, once,
/// refusing it when its SHA-256 is not the fit's `model_hash` (empty: no check).
/// Core's `ModelSource::read_verified` compares the hash before it parses, so a
/// file edited after the fit is reported as edited - core's own `model hash
/// mismatch` text, the one `resolve_fit_inputs` raises - before the from-fit
/// prologue can blame the fit for lacking bindings the edit asked for (ferx-r
/// #492). The text and the parse it returns are that same read, which is what
/// `bind_layout_from_fit` lays out. The refusal is coded (ferx-core #2027):
/// an edited file reaches R as `E_FIT_INPUT_CHANGED`, as an edited data file
/// does, and a file that no longer parses with its parse code. `entry` is the
/// error's context, which its `Display` prints, so no prefix is added.
fn read_fit_model(
    entry: &str,
    model_path: &str,
    model_hash: &str,
) -> std::result::Result<ferx_core::ModelSource, String> {
    ferx_core::ModelSource::read_verified(
        model_path,
        (!model_hash.is_empty()).then_some(model_hash),
        entry,
    )
    .map_err(|e| engine_refusal("", e))
}

/// Lay the glue's own parse out on a fit's data-derived bindings, for SIR and
/// the standalone covariance step, which hold no population here. `parsed` and
/// `model_text` are one `read_fit_model` read. It sizes the
/// skeleton `FitResult` (theta count, names, FIX flags) and puts the bindings in
/// its `data_bindings`. The layout is core's `layout_from_fit`, the model half
/// of `bind_from_fit`, behind the same prologue as `bind_design_from_fit`:
/// malformed bindings (a split contrast group, a recorded `auto` contrast, a
/// missing block or one the model does not declare, statistics for a covariate
/// no relation reads) are refused here, before the skeleton is built. A
/// repeated label never gets this far: `level_bindings_from_r` refuses it
/// first, naming the R column. The engine re-binds the re-read data from the
/// skeleton's bindings before it reads theta (`resolve_fit_inputs`), which is
/// where a level the fit never observed is refused.
fn bind_layout_from_fit(
    parsed: &mut ParsedModel,
    model_text: &str,
    fitted: &DataBindings,
) -> std::result::Result<(), BindError> {
    refuse_unbound_levels(parsed, fitted)?;
    Ok(ferx_core::api::layout_from_fit(parsed, model_text, fitted)?)
}

/// The refusal for a level model paired with a fit that carries no bindings,
/// shared by the glue's from-fit paths so the text cannot drift between them.
/// `ferx_sir()` and `ferx_covariance()` get core's own refusal instead.
fn no_fit_levels_error(model: &CompiledModel) -> String {
    format!(
        "the model declares the theta level block(s) {}, but this fit carries no theta \
         level bindings (`fit$theta_levels` is empty or absent), so there is no fitted \
         theta layout to place the design on. A fit made, or a .fitrx bundle saved, before \
         ferx recorded the bindings does not carry them. Refit with \
         `ferx_fit()` to record them.",
        level_block_names(model)
    )
}

/// The DSL token for a level contrast - the spelling `contrast = ...` takes in
/// a model file. Exhaustive with no wildcard: a contrast ferx-core adds is a
/// compile error here rather than a fit whose bindings cannot travel.
fn level_contrast_token(contrast: LevelContrast) -> &'static str {
    match contrast {
        LevelContrast::Auto => "auto",
        LevelContrast::SumToZero => "sum_to_zero",
        LevelContrast::SumToZeroWithin => "sum_to_zero_within",
        LevelContrast::Ref => "ref",
        LevelContrast::Unconstrained => "none",
    }
}

/// The inverse of [`level_contrast_token`], on the canonical spelling only: the
/// tokens come from a fit, not from a user, so anything else means the fit was
/// edited and is refused by name rather than read as some default.
fn level_contrast_from_token(token: &str) -> std::result::Result<LevelContrast, String> {
    match token {
        "auto" => Ok(LevelContrast::Auto),
        "sum_to_zero" => Ok(LevelContrast::SumToZero),
        "sum_to_zero_within" => Ok(LevelContrast::SumToZeroWithin),
        "ref" => Ok(LevelContrast::Ref),
        "none" => Ok(LevelContrast::Unconstrained),
        other => Err(format!(
            "the fit's theta level bindings (`fit$theta_levels`) carry the unknown contrast \
             `{other}`; expected one of auto, sum_to_zero, sum_to_zero_within, ref, none"
        )),
    }
}

/// `fit$theta_levels`: one row per level, blocks in declaration order and
/// levels in the order the engine bound them. `theta_name` is the level's entry
/// in `theta_names` (`NAME[label]`), NA for a level the contrast derives from
/// the others. `value` is the level's value at the fitted `theta`, derived
/// levels included, as the engine's own evaluator reads it
/// ([`ferx_core::theta_level_values`], ferx-r #430), so R never re-derives a
/// contrast. `se`, `sir_lo` and `sir_hi` are the engine's uncertainty per level
/// (ferx-core #1890, ferx-r #528): a free level's are its `se_theta` and
/// `sir_ci_theta` entries, a sum-to-zero dependent level's the delta-method
/// standard error and the percentile interval of the negated sum. NA for a
/// `ref` reference level, for every level without a covariance (`se`) or
/// without kept SIR draws (`sir_lo`, `sir_hi`). `profiled` is TRUE on every
/// level of a block the fit solved for rather than searched (ferx-core #1065),
/// read from the fit's `profiled_blocks`. `se` is also NA for a level the
/// covariance step held (`held`: a profiled level on its declared bound,
/// ferx-core #2112, or a level θ collapsed onto the internal guard, #2797): the
/// engine reports `0.0` there, as for a FIX theta, which is not a standard
/// error. Zero rows for a model with
/// no level block.
#[allow(clippy::too_many_arguments)]
fn level_bindings_to_r(
    model: &CompiledModel,
    bindings: &LevelBindings,
    profiled_blocks: &[String],
    held: &[usize],
    theta_names: &[String],
    theta: &[f64],
    covariance: Option<&DMatrix<f64>>,
    sir_resamples_packed: Option<&[Vec<f64>]>,
) -> std::result::Result<Robj, String> {
    // Declaration order. Both binders key the bindings by the model's own
    // declarations, so a binding for an undeclared block cannot reach here.
    let order: Vec<&str> = model
        .theta_blocks()
        .level_blocks()
        .iter()
        .map(|d| d.name())
        .filter(|n| bindings.contains_key(*n))
        .collect();
    debug_assert_eq!(
        order.len(),
        bindings.len(),
        "level bindings for a block the model does not declare"
    );

    // Only a model with a bound block asks the engine: it refuses a theta of
    // the wrong length, and a model without one has nothing to report.
    let values = if order.is_empty() {
        std::collections::HashMap::new()
    } else {
        ferx_core::theta_level_values(model, theta, covariance, sir_resamples_packed)
            .map_err(|e| format!("theta level values: {e}"))?
    };

    let mut block: Vec<String> = Vec::new();
    let mut index: Vec<i32> = Vec::new();
    let mut label: Vec<String> = Vec::new();
    let mut group: Vec<Option<i32>> = Vec::new();
    let mut contrast: Vec<String> = Vec::new();
    let mut profiled: Vec<bool> = Vec::new();
    let mut theta_name: Vec<Option<String>> = Vec::new();
    let mut value: Vec<f64> = Vec::new();
    let mut se: Vec<Option<f64>> = Vec::new();
    let mut sir_lo: Vec<Option<f64>> = Vec::new();
    let mut sir_hi: Vec<Option<f64>> = Vec::new();
    for name in order {
        let b = &bindings[name];
        // Joined by label, not position, and a level the engine does not report
        // is refused rather than given a neighbour's value.
        let block_values = values.get(name);
        for (i, l) in b.labels.iter().enumerate() {
            let tn = format!("{name}[{l}]");
            let v = block_values
                .and_then(|vs| vs.iter().find(|v| &v.label == l))
                .ok_or_else(|| {
                    format!("theta {name}: the engine reports no value for level `{l}`")
                })?;
            block.push(name.to_string());
            index.push(i as i32 + 1);
            label.push(l.clone());
            group.push(b.groups.get(i).map(|g| *g as i32));
            contrast.push(level_contrast_token(b.contrast).to_string());
            profiled.push(profiled_blocks.iter().any(|p| p == name));
            theta_name.push(theta_names.contains(&tn).then_some(tn));
            value.push(v.value);
            se.push(v.se.filter(|_| !v.theta_index.is_some_and(|k| held.contains(&k))));
            sir_lo.push(v.sir_ci.map(|(lo, _)| lo));
            sir_hi.push(v.sir_ci.map(|(_, hi)| hi));
        }
    }
    let n = block.len();
    Ok(finish_df(
        vec![
            ("block", block.into()),
            ("index", index.into()),
            ("label", label.into()),
            ("group", group.into()),
            ("contrast", contrast.into()),
            ("profiled", profiled.into()),
            ("theta_name", theta_name.into()),
            ("value", value.into()),
            ("se", se.into()),
            ("sir_lo", sir_lo.into()),
            ("sir_hi", sir_hi.into()),
        ],
        n,
    ))
}

/// `fit$theta_levels` for a fit read from a `.fitrx` bundle's native
/// `data_bindings.levels` (ferx-r #466).
///
/// The wire carries each block's `{labels, groups, contrast}`, keyed by block
/// name in sorted order: not the model's declaration order, not which level has
/// its own theta, and not the fitted value of a derived level. All three are
/// the model's, so the bundle's own model file is laid out on the bindings with
/// core's `layout_from_fit` (the from-fit prologue SIR and covariance run) and
/// the frame is built by `level_bindings_to_r`, the builder `ferx_fit()` uses.
/// A loaded fit's frame and a fresh fit's are therefore one construction.
///
/// The model file is checked against the fit's `model_hash` before it is
/// parsed (`read_fit_model`, as SIR and covariance do, #492): the layout places
/// theta by position, so a file edited since the fit would give every level a
/// neighbour's value without an error (PR #529 review, finding 1).
///
/// @param model_path Path to the bundle's model file.
/// @param model_hash The fit's `model_hash`; empty skips the check.
/// @param theta,theta_names The fit's theta and its names.
/// @param fit_bindings The fit's data-derived bindings, as
///   `.ferx_fit_binding_args()` flattens them.
/// @param cov_matrix_flat,cov_matrix_dim The fit's packed-space covariance
///   (`fit$cov_matrix`), row-major; empty and 0 for a fit without one.
/// @param sir_resamples_flat,sir_resamples_n,sir_resamples_dim The fit's kept
///   SIR draws (`fit$sir_resamples`); empty and 0 when none were kept.
/// @return A data frame with the columns of `fit$theta_levels`.
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_theta_levels_from_fit(
    model_path: &str,
    model_hash: &str,
    theta: Vec<f64>,
    theta_names: Vec<String>,
    fit_bindings: List,
    cov_matrix_flat: Vec<f64>,
    cov_matrix_dim: i32,
    sir_resamples_flat: Vec<f64>,
    sir_resamples_n: i32,
    sir_resamples_dim: i32,
) -> Robj {
    entry(move || {
        let src = read_fit_model("ferx_load_fit", model_path, model_hash)?;
        let mut parsed = src.parsed;
        let fitted = fit_bindings_from_r(&fit_bindings)?;
        // The layout refusal is uncoded on purpose (not `engine_refusal`): the
        // caller words it as a malformed bundle. The read above is coded, so
        // an edited model file reaches the caller as E_FIT_INPUT_CHANGED.
        bind_layout_from_fit(&mut parsed, &src.text, &fitted).map_err(|e| e.to_string())?;
        // The same covariance and draws a live fit hands the engine (#528),
        // rebuilt from R's flat copies. A shape that does not match is
        // refused, never read as "no uncertainty".
        let cd = cov_matrix_dim.max(0) as usize;
        if cov_matrix_flat.len() != cd * cd {
            return Err(format!(
                "the fit's cov_matrix holds {} values, not {cd} x {cd}",
                cov_matrix_flat.len()
            ));
        }
        let covariance = (cd > 0).then(|| DMatrix::from_row_slice(cd, cd, &cov_matrix_flat));
        let (n, pd) = (
            sir_resamples_n.max(0) as usize,
            sir_resamples_dim.max(0) as usize,
        );
        if sir_resamples_flat.len() != n * pd {
            return Err(format!(
                "the fit's sir_resamples hold {} values, not {n} x {pd}",
                sir_resamples_flat.len()
            ));
        }
        let draws: Option<Vec<Vec<f64>>> = (n > 0 && pd > 0)
            .then(|| sir_resamples_flat.chunks(pd).map(<[f64]>::to_vec).collect());
        level_bindings_to_r(
            &parsed.model,
            &fitted.levels,
            &profiled_blocks_from_r(&fit_bindings)?,
            &profiled_levels_at_bound_from_r(&fit_bindings, &theta_names)?,
            &theta_names,
            &theta,
            covariance.as_ref(),
            draws.as_deref(),
        )
    })
}

/// R's `NULL`.
fn r_null() -> Robj {
    ().into()
}

/// The bundle entry `name`, or `None` when the bundle has none.
fn bundle_entry(bundle: &[u8], name: &str) -> std::result::Result<Option<Vec<u8>>, String> {
    use std::io::Read;
    let mut archive = zip::ZipArchive::new(std::io::Cursor::new(bundle))
        .map_err(|e| format!("not a .fitrx archive: {e}"))?;
    let Some(i) = archive.index_for_name(name) else {
        return Ok(None);
    };
    let mut file = archive.by_index(i).map_err(|e| format!("{name}: {e}"))?;
    let mut bytes = Vec::new();
    file.read_to_end(&mut bytes).map_err(|e| format!("{name}: {e}"))?;
    Ok(Some(bytes))
}

/// A bundle CSV entry as its header and its rows of cells, or `None` when absent.
fn bundle_csv(
    bundle: &[u8],
    name: &str,
) -> std::result::Result<Option<(Vec<String>, Vec<Vec<String>>)>, String> {
    let Some(bytes) = bundle_entry(bundle, name)? else {
        return Ok(None);
    };
    let text = String::from_utf8(bytes).map_err(|e| format!("{name}: {e}"))?;
    let mut records = csv_records(&text).into_iter();
    let header = records.next().unwrap_or_default();
    Ok(Some((header, records.collect())))
}

/// The rows of a CSV text, as cells. A cell may be double-quoted, a `""` inside it
/// one quote, and a quoted cell may hold a newline, as a subject ID can. Blank lines
/// are skipped.
fn csv_records(text: &str) -> Vec<Vec<String>> {
    let mut records = Vec::new();
    let mut row = Vec::new();
    let mut cell = String::new();
    let mut quoted = false;
    let mut was_quoted = false;
    let mut chars = text.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '"' if quoted && chars.peek() == Some(&'"') => {
                cell.push('"');
                chars.next();
            }
            '"' => {
                quoted = !quoted;
                was_quoted = true;
            }
            ',' if !quoted => row.push(std::mem::take(&mut cell)),
            '\r' if !quoted && chars.peek() == Some(&'\n') => {}
            '\n' if !quoted => {
                if !row.is_empty() || !cell.is_empty() || was_quoted {
                    row.push(std::mem::take(&mut cell));
                    records.push(std::mem::take(&mut row));
                }
                was_quoted = false;
            }
            c => cell.push(c),
        }
    }
    if !row.is_empty() || !cell.is_empty() || was_quoted {
        row.push(cell);
        records.push(row);
    }
    records
}

/// A bundle's numeric CSV cell: empty, or anything that is not a number, is `NaN`.
fn csv_number(cell: &str) -> f64 {
    cell.parse().unwrap_or(f64::NAN)
}

/// The entry naming the characters that stand in for line breaks in a bundle's CSV
/// entries. A bundle without it holds none: any private-use character in it is an ID's
/// own. Core copies nothing it does not know, so the glue carries it across a rewrite.
const LINE_BREAKS_ENTRY: &str = "subject_id_line_breaks.json";

/// What stands in for a newline and a carriage return inside a quoted CSV cell, as
/// ferx-core reads its entries line by line (`str::lines`): a subject ID holding a
/// newline, which its own writer quotes, would split the row. Both are private-use
/// characters no CSV entry of the bundle holds, so what they restore is unambiguous.
#[derive(Clone, Copy)]
struct LineBreakEscapes {
    newline: char,
    carriage_return: char,
}

impl LineBreakEscapes {
    /// Two characters no entry of `csvs` holds.
    fn unused_in(csvs: &[(String, Vec<u8>)]) -> std::result::Result<Self, String> {
        let used: std::collections::HashSet<char> = csvs
            .iter()
            .flat_map(|(_, csv)| String::from_utf8_lossy(csv).chars().collect::<Vec<_>>())
            .collect();
        let mut free = ('\u{E000}'..='\u{F8FF}').filter(|c| !used.contains(c));
        match (free.next(), free.next()) {
            (Some(newline), Some(carriage_return)) => Ok(Self { newline, carriage_return }),
            _ => Err("no private-use character is free to escape a line break".to_string()),
        }
    }

    /// The escapes `bundle` records. One it records badly is refused: its IDs could not
    /// be restored.
    fn recorded(bundle: &[u8]) -> std::result::Result<Option<Self>, String> {
        let Some(bytes) = bundle_entry(bundle, LINE_BREAKS_ENTRY)? else {
            return Ok(None);
        };
        let wire = serde_json::from_slice::<serde_json::Value>(&bytes).ok();
        let one_char = |key: &str| {
            let text = wire.as_ref()?.get(key)?.as_str()?;
            let mut chars = text.chars();
            chars.next().filter(|_| chars.next().is_none())
        };
        match (one_char("newline"), one_char("carriage_return")) {
            (Some(newline), Some(carriage_return)) => {
                Ok(Some(Self { newline, carriage_return }))
            }
            _ => Err(format!("{LINE_BREAKS_ENTRY}: not two single characters")),
        }
    }

    fn to_json(self) -> Vec<u8> {
        serde_json::json!({
            "newline": self.newline.to_string(),
            "carriage_return": self.carriage_return.to_string(),
        })
        .to_string()
        .into_bytes()
    }

    /// `csv` with the line breaks inside its quoted cells escaped.
    fn escape_csv(self, csv: &[u8]) -> Vec<u8> {
        let mut quoted = false;
        let mut out = Vec::with_capacity(csv.len());
        let mut buf = [0u8; 4];
        for &b in csv {
            match b {
                b'"' => quoted = !quoted,
                b'\n' | b'\r' if quoted => {
                    let c = if b == b'\n' { self.newline } else { self.carriage_return };
                    out.extend_from_slice(c.encode_utf8(&mut buf).as_bytes());
                    continue;
                }
                _ => {}
            }
            out.push(b);
        }
        out
    }

    fn escape_id(self, id: &str) -> String {
        id.replace('\n', &self.newline.to_string())
            .replace('\r', &self.carriage_return.to_string())
    }

    fn restore_id(self, id: &str) -> String {
        id.replace(self.newline, "\n").replace(self.carriage_return, "\r")
    }
}

/// Whether a quoted cell of `csv` holds a line break.
fn has_quoted_line_break(csv: &[u8]) -> bool {
    let mut quoted = false;
    csv.iter().any(|&b| {
        if b == b'"' {
            quoted = !quoted;
        }
        quoted && (b == b'\n' || b == b'\r')
    })
}

/// The escapes that make `bundle` readable line by line, and the entries to change for
/// them: none when no CSV entry needs it. `data.csv` stays verbatim, as core reads it
/// with a real CSV reader.
fn line_break_changes(
    bundle: &[u8],
) -> std::result::Result<(Option<LineBreakEscapes>, HashMap<String, Option<Vec<u8>>>), String> {
    let recorded = LineBreakEscapes::recorded(bundle)?;
    let mut changes = HashMap::new();
    let archive = zip::ZipArchive::new(std::io::Cursor::new(bundle))
        .map_err(|e| format!("not a .fitrx archive: {e}"))?;
    let names: Vec<String> = archive
        .file_names()
        .filter_map(|name| name.ok().map(|n| n.into_owned()))
        .filter(|n| n.ends_with(".csv") && n != "data.csv")
        .collect();
    let mut csvs = Vec::with_capacity(names.len());
    for name in names {
        if let Some(csv) = bundle_entry(bundle, &name)? {
            csvs.push((name, csv));
        }
    }
    if !csvs.iter().any(|(_, csv)| has_quoted_line_break(csv)) {
        return Ok((recorded, changes));
    }
    let escapes = match recorded {
        Some(escapes) => escapes,
        None => {
            let escapes = LineBreakEscapes::unused_in(&csvs)?;
            changes.insert(LINE_BREAKS_ENTRY.to_string(), Some(escapes.to_json()));
            escapes
        }
    };
    for (name, csv) in &csvs {
        if has_quoted_line_break(csv) {
            changes.insert(name.clone(), Some(escapes.escape_csv(csv)));
        }
    }
    Ok((Some(escapes), changes))
}

/// `bundle` with each entry of `changes` set to its bytes, or removed for `None`, and
/// every other entry copied as it is. The manifest goes last, as core writes it, and
/// lists what the new bundle holds; one that does not parse is copied, for core's
/// loader to refuse in its own words.
fn bundle_with_entries(
    bundle: &[u8],
    changes: &HashMap<String, Option<Vec<u8>>>,
) -> std::result::Result<Vec<u8>, String> {
    use std::io::Write;
    const MANIFEST: &str = "manifest.json";
    let fail = |e: zip::result::ZipError| format!("not a .fitrx archive: {e}");
    let mut archive = zip::ZipArchive::new(std::io::Cursor::new(bundle)).map_err(fail)?;
    let mut out = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
    let options = zip::write::SimpleFileOptions::default()
        .compression_method(zip::CompressionMethod::Deflated);
    let put = |out: &mut zip::ZipWriter<_>, name: &str, bytes: &[u8]| {
        out.start_file(name, options).map_err(fail)?;
        out.write_all(bytes).map_err(|e| format!("{name}: {e}"))
    };
    let mut entries = vec![MANIFEST.to_string()];
    for i in 0..archive.len() {
        let file = archive.by_index_raw(i).map_err(fail)?;
        let name = file.name().map_err(fail)?.to_string();
        if name == MANIFEST {
            continue;
        }
        match changes.get(&name) {
            Some(None) => continue,
            Some(Some(bytes)) => put(&mut out, &name, bytes)?,
            None => out.raw_copy_file(file).map_err(fail)?,
        }
        entries.push(name);
    }
    let mut added: Vec<&String> = changes
        .iter()
        .filter(|(name, bytes)| bytes.is_some() && !entries.contains(name))
        .map(|(name, _)| name)
        .collect();
    added.sort();
    for name in added {
        if let Some(Some(bytes)) = changes.get(name) {
            put(&mut out, name, bytes)?;
            entries.push(name.clone());
        }
    }
    if let Some(manifest) = bundle_entry(bundle, MANIFEST)? {
        let updated = serde_json::from_slice::<serde_json::Value>(&manifest)
            .ok()
            .and_then(|mut wire| {
                *wire.get_mut("entries")? = entries.into();
                serde_json::to_vec_pretty(&wire).ok()
            });
        put(&mut out, MANIFEST, updated.as_deref().unwrap_or(&manifest))?;
    }
    Ok(out.finish().map_err(fail)?.into_inner())
}

/// The keys of a settings record (`fit.json` object) that are not in `known`.
fn unknown_record_keys(record: Option<&serde_json::Value>, known: &[&str]) -> Vec<String> {
    record
        .and_then(serde_json::Value::as_object)
        .map_or_else(Vec::new, |r| {
            r.keys().filter(|k| !known.contains(&k.as_str())).cloned().collect()
        })
}

/// Whether `value` is an `iov_occasion` this ferx can read.
fn known_iov_occasion(value: &serde_json::Value) -> bool {
    match serde_json::from_value::<IovOccasionRule>(value.clone()) {
        Ok(IovOccasionRule::TimeWindows(edges)) => {
            !edges.is_empty() && edges.iter().all(|e| e.is_finite())
        }
        Ok(_) => true,
        Err(_) => false,
    }
}

/// What [`prepare_bundle`] did to a bundle.
#[derive(Default)]
struct PreparedBundle {
    /// The bundle to hand core, when it differs from the one read.
    bytes: Option<Vec<u8>>,
    /// What stands in for line breaks in the IDs core reads from it.
    escapes: Option<LineBreakEscapes>,
    /// The keys of `scoring_settings` / `sir.settings` this ferx does not know, which
    /// core's reader skips.
    dropped_scoring: Vec<String>,
    dropped_sir: Vec<String>,
    /// The JSON of an `iov_occasion` this ferx cannot read.
    dropped_iov_occasion: Option<String>,
}

/// Make a bundle fit to hand ferx-core's loader, which would otherwise misread it.
///
/// Core's reader skips a key it does not know inside `scoring_settings` and
/// `sir.settings` (a record from a newer ferx-core) and keeps the rest of the record,
/// without a word. Such keys are only collected here, for the caller to warn about
/// (ferx-r #535, #857); the bytes are left as they are. An `iov_occasion` of an
/// unknown shape fails core's whole read, and is dropped (ferx-r #524).
///
/// Line breaks inside quoted cells are escaped (see [`line_break_changes`]).
fn prepare_bundle(bundle: &[u8]) -> std::result::Result<PreparedBundle, String> {
    let mut prepared = PreparedBundle::default();
    // A bundle that does not get this far is core's to refuse, in its own words.
    if zip::ZipArchive::new(std::io::Cursor::new(bundle)).is_err() {
        return Ok(prepared);
    }
    let (escapes, mut replaced) = line_break_changes(bundle)?;
    prepared.escapes = escapes;

    let wire = bundle_entry(bundle, "fit.json")?
        .and_then(|bytes| serde_json::from_slice::<serde_json::Value>(&bytes).ok());
    if let Some(mut wire) = wire {
        let scoring: Vec<&str> = SCORING_KEYS.iter().map(|k| k.name).collect();
        let sir: Vec<&str> = scoring
            .iter()
            .copied()
            .chain(SIR_KEYS.iter().map(|k| k.name))
            .collect();
        prepared.dropped_scoring = unknown_record_keys(wire.get("scoring_settings"), &scoring);
        prepared.dropped_sir =
            unknown_record_keys(wire.pointer("/sir/settings"), &sir);
        prepared.dropped_iov_occasion = wire
            .get("iov_occasion")
            .filter(|v| !v.is_null() && !known_iov_occasion(v))
            .map(serde_json::Value::to_string);

        if prepared.dropped_iov_occasion.is_some() {
            let top = wire.as_object_mut().ok_or("fit.json: not an object")?;
            top.remove("iov_occasion");
            let json = serde_json::to_vec(&wire).map_err(|e| format!("fit.json: {e}"))?;
            replaced.insert("fit.json".to_string(), Some(json));
        }
    }
    if !replaced.is_empty() {
        prepared.bytes = Some(bundle_with_entries(bundle, &replaced)?);
    }
    Ok(prepared)
}

/// Every `ID` column the glue returns to R: character, each cell the subject's ID
/// text verbatim, as `fit$subject_ids` and the `.fitrx` bundle hold it (#786). An
/// ID is a key, not a quantity: parsing it to a number turns `"001"` into `1`,
/// merges subjects `1` and `1.0`, and makes the column's type depend on the data.
/// `tools/check-glue-id-columns.sh` fails a returned `("ID", ..)` column built any
/// other way. A cell that names no subject (a population-level row) is `NA`.
fn subject_id_column<I>(ids: I) -> Robj
where
    I: IntoIterator,
    I::Item: SubjectIdCell,
{
    ids.into_iter()
        .map(SubjectIdCell::into_cell)
        .collect::<Vec<Option<String>>>()
        .into()
}

/// A cell of [`subject_id_column`]: a subject's ID text, or `None` for `NA`.
trait SubjectIdCell {
    fn into_cell(self) -> Option<String>;
}
impl SubjectIdCell for String {
    fn into_cell(self) -> Option<String> {
        Some(self)
    }
}
impl SubjectIdCell for &String {
    fn into_cell(self) -> Option<String> {
        Some(self.clone())
    }
}
impl SubjectIdCell for &str {
    fn into_cell(self) -> Option<String> {
        Some(self.to_string())
    }
}
impl SubjectIdCell for Option<String> {
    fn into_cell(self) -> Option<String> {
        self
    }
}

/// Each sdtab row's subject (0-based), in the order `ferx_core::io::output::sdtab`
/// lays the rows out and [`sdtab_entries`] writes them: every subject's Gaussian
/// rows in subject order, then every subject's discrete rows, then every subject's
/// time-to-event rows.
fn sdtab_row_subjects(fit: &FitResult) -> Vec<usize> {
    let repeat = |count: &dyn Fn(&SubjectResult) -> usize| -> Vec<usize> {
        fit.subjects
            .iter()
            .enumerate()
            .flat_map(|(si, sr)| std::iter::repeat_n(si, count(sr)))
            .collect()
    };
    let mut rows = repeat(&|sr| sr.ipred.len());
    rows.extend(repeat(&|sr| sr.discrete_rows.len()));
    rows.extend(repeat(&|sr| sr.tte_rows.len()));
    rows
}

/// The bundle entry holding the discrete and time-to-event rows of `fit$sdtab` in
/// full: `SUBJECT` (the row's subject, by 1-based position), then the sdtab columns,
/// discrete rows before time-to-event ones. The glue adds it because
/// `predictions_discrete.csv` has a fixed, narrower layout. Core keeps the
/// time-to-event rows in its own `predictions_tte.csv` since ferx-core #911; they
/// stay here too, so a bundle still loads whole in a ferx built before that. Core's
/// loader ignores this entry.
const ENDPOINT_ROWS_ENTRY: &str = "sdtab_endpoint_rows.csv";

/// A CSV text cell, quoted as core's writer quotes one, carriage returns too.
fn csv_text_cell(text: &str) -> String {
    if text.contains([',', '"', '\n', '\r']) {
        format!("\"{}\"", text.replace('"', "\"\""))
    } else {
        text.to_string()
    }
}

/// A CSV number cell: the shortest text that reads back as the same double, in
/// positional form so a count stays a whole number for core's integer columns. A
/// missing value is empty.
fn csv_number_cell(value: f64) -> String {
    if value.is_nan() {
        String::new()
    } else {
        format!("{value}")
    }
}

/// The entries holding `sdtab`, every column of it, for `fit`: the Gaussian rows as
/// `predictions.csv` and the others as [`ENDPOINT_ROWS_ENTRY`]. Core's own
/// `predictions.csv` has a fixed set of columns, and its loader reads the ones it
/// knows from a wider table by name. Rows follow `ferx_core::io::output::sdtab`: each
/// subject's Gaussian rows in subject order, then each subject's discrete rows, then
/// each subject's time-to-event rows. The `ID` cell is the subject's ID as text, which
/// core's loader checks against `ebes.csv`.
fn sdtab_entries(
    fit: &FitResult,
    sdtab: &[(String, Vec<f64>)],
) -> std::result::Result<HashMap<String, Option<Vec<u8>>>, String> {
    // The one layout `fit$sdtab`'s `ID` is filled from (#786 review, finding 5).
    let mut gaussian = sdtab_row_subjects(fit);
    let n_gaussian: usize = fit.subjects.iter().map(|sr| sr.ipred.len()).sum();
    let endpoint = gaussian.split_off(n_gaussian);

    let n_rows = sdtab.first().map_or(0, |(_, values)| values.len());
    if n_rows != gaussian.len() + endpoint.len() || sdtab.iter().any(|(_, v)| v.len() != n_rows) {
        return Err(format!(
            "the sdtab has {n_rows} rows, and the fit's subjects count {} Gaussian and {} other \
             rows",
            gaussian.len(),
            endpoint.len()
        ));
    }
    let names: Vec<&str> = sdtab.iter().map(|(name, _)| name.as_str()).collect();
    let row = |at: usize, si: usize| -> String {
        sdtab
            .iter()
            .map(|(name, values)| match name.as_str() {
                "ID" => csv_text_cell(&fit.subjects[si].id),
                _ => csv_number_cell(values[at]),
            })
            .collect::<Vec<_>>()
            .join(",")
    };
    let mut predictions = names.join(",");
    predictions.push('\n');
    for (at, &si) in gaussian.iter().enumerate() {
        predictions.push_str(&row(at, si));
        predictions.push('\n');
    }
    let mut changes = HashMap::from([(
        "predictions.csv".to_string(),
        Some(predictions.into_bytes()),
    )]);
    let endpoint_rows = (!endpoint.is_empty()).then(|| {
        let mut text = format!("SUBJECT,{}\n", names.join(","));
        for (k, &si) in endpoint.iter().enumerate() {
            text.push_str(&format!("{},{}\n", si + 1, row(gaussian.len() + k, si)));
        }
        text.into_bytes()
    });
    changes.insert(ENDPOINT_ROWS_ENTRY.to_string(), endpoint_rows);
    Ok(changes)
}

/// A fit's bundle read back for a step that writes a new one.
struct BundleFit {
    /// The fit, its subject IDs as the data has them.
    fit: FitResult,
    /// The bundle as core reads it (see [`prepare_bundle`]).
    for_core: Vec<u8>,
    /// What stands in for line breaks in `for_core`.
    escapes: Option<LineBreakEscapes>,
}

/// Read `bundle` for a step that returns new bytes. The population is left to the step,
/// which re-reads it from the fit's data file.
fn read_bundle_fit(bundle: &[u8]) -> std::result::Result<BundleFit, String> {
    let prepared = prepare_bundle(bundle)?;
    let escapes = prepared.escapes;
    let for_core = prepared.bytes.unwrap_or_else(|| bundle.to_vec());
    let loaded = ferx_core::io::fitrx::load_fit_from_bytes_without_population(&for_core)
        .map_err(|e| format!("cannot read this fit's bundle: {e}"))?;
    let mut fit = loaded.fit;
    restore_subject_ids(&mut fit, escapes);
    check_loaded_fit(&fit)?;
    Ok(BundleFit { fit, for_core, escapes })
}

/// Refuse what the bytes lack for a post-hoc step on `model`, where core would carry
/// on and give another answer. Core rebuilds a free `block_sigma` correlation the fit
/// has no value for at its declared value (ferx-r #480), and re-solves cold from kappa
/// EBEs that do not cover every subject, which only FOCE and FOCEI repeat exactly
/// (ferx-r #591). Bundles core wrote pass; these are for an edited or damaged one.
fn check_step_fit(
    entry_point: &str,
    fit: &FitResult,
    model: &CompiledModel,
) -> std::result::Result<(), String> {
    let rho: Vec<f64> = fit.residual_correlations.iter().map(|c| c.rho).collect();
    let pairs: Vec<i32> = fit
        .residual_correlations
        .iter()
        .flat_map(|c| [c.sigma_i as i32 + 1, c.sigma_j as i32 + 1])
        .collect();
    residual_correlations_from_fit(model, &rho, &pairs)
        .map_err(|e| format!("{entry_point}: {e}"))?;
    if !fit.ebe_kappas.is_empty() {
        let empty = |i: usize| fit.ebe_kappas.get(i).is_none_or(Vec::is_empty);
        if let Some(i) = (0..fit.subjects.len()).find(|&i| empty(i)) {
            return Err(format!(
                "{entry_point}: the fit has no kappa EBEs for subject `{}`",
                fit.subjects[i].id
            ));
        }
    }
    Ok(())
}

/// `result` as a bundle can hold it. JSON has no NaN or infinity, so core writes a
/// non-finite gradient component as `null`, and its reader then refuses the whole
/// bundle (`Vec<f64>`). The gradient goes, with its label, and the fit reads as one that
/// reported none.
fn writable_fit(result: &FitResult) -> std::borrow::Cow<'_, FitResult> {
    use std::borrow::Cow;
    let finite = result
        .final_gradient
        .as_ref()
        .is_none_or(|g| g.iter().all(|v| v.is_finite()));
    if finite {
        return Cow::Borrowed(result);
    }
    let mut fit = result.clone();
    fit.final_gradient = None;
    fit.final_gradient_source = None;
    Cow::Owned(fit)
}

/// `edit` applied to every subject ID a fit holds.
fn map_subject_ids(fit: &mut FitResult, edit: &dyn Fn(&str) -> String) {
    for subject in &mut fit.subjects {
        subject.id = edit(&subject.id);
    }
    if let Some(table) = &mut fit.covariate_table {
        for row in &mut table.rows {
            row.id = edit(&row.id);
        }
    }
}

/// `fit`'s subject IDs as the data has them.
fn restore_subject_ids(fit: &mut FitResult, escapes: Option<LineBreakEscapes>) {
    if let Some(escapes) = escapes {
        map_subject_ids(fit, &|id| escapes.restore_id(id));
    }
}

/// The bundle of `result`, a fit [`read_bundle_fit`] read as `read`, whose subjects'
/// rows have not changed. Core writes it from `result` with no population, taking the
/// data columns and any `data.csv` from the bundle; the bundle's sdtab entries then go
/// back, as core writes its narrower table. An ID holding a line break stays escaped,
/// and the new bundle records how.
fn rewritten_bundle(
    result: &FitResult,
    read: &BundleFit,
) -> std::result::Result<Vec<u8>, String> {
    let mut result = writable_fit(result).into_owned();
    if let Some(escapes) = read.escapes {
        map_subject_ids(&mut result, &|id| escapes.escape_id(id));
    }
    // Core's bundle-based save writes to a path only, and follows a symlink there, so
    // the path is in a new directory only this user can enter, under a name nobody can
    // guess: a predictable one in a shared temp directory would let another local user
    // aim the write at any file this process can write. Dropped, it goes with the file.
    let dir = tempfile::tempdir().map_err(|e| format!("cannot create a temp directory: {e}"))?;
    let path = dir.path().join("bundle.fitrx");
    let saved = ferx_core::io::fitrx::save_fit_from_bundle(
        &result,
        &read.for_core,
        &path,
        ferx_core::io::fitrx::SaveFitOptions::default(),
    )
    .map_err(|e| e.to_string())
    .and_then(|()| std::fs::read(&path).map_err(|e| e.to_string()));
    let bytes = saved?;
    let mut changes = HashMap::new();
    for name in ["predictions.csv", ENDPOINT_ROWS_ENTRY, LINE_BREAKS_ENTRY] {
        changes.insert(name.to_string(), bundle_entry(&read.for_core, name)?);
    }
    bundle_with_entries(&bytes, &changes)
}

/// `fit$sdtab`, each of its rows' subject (0-based) and each subject's occasion
/// labels, read from the rows the bundle records, since a bundle need not hold the
/// data they were computed from. The `ID` column holds placeholders: R gets the
/// subjects' text ([`sdtab_to_dataframe`]).
///
/// The Gaussian rows are `predictions.csv`. The other rows are
/// [`ENDPOINT_ROWS_ENTRY`], or for a bundle without it (one core wrote) the discrete
/// rows core loaded, under the columns they have. The time-to-event rows also go back
/// on `fit`, as the subject counts in `fit$subject_summary` read them from there.
///
/// `population` is the bundle's `data.csv` as core reads it, when it has one: the
/// Gaussian rows' `CMT` for a bundle whose `predictions.csv` has none (core's own),
/// and the cells of a core-written bundle's discrete and time-to-event rows, which
/// core's sdtab fills from the data (`TAD`, `TAFD`, `OCC`; ferx-core #3586).
fn recorded_rows(
    bundle: &[u8],
    fit: &mut FitResult,
    population: Option<&Population>,
) -> std::result::Result<(Vec<(String, Vec<f64>)>, Vec<usize>, Vec<Vec<u32>>), String> {
    let (header, rows) = bundle_csv(bundle, "predictions.csv")?
        .ok_or_else(|| "the bundle has no predictions.csv".to_string())?;
    let mut cols: Vec<(String, Vec<f64>)> = header
        .iter()
        .enumerate()
        .map(|(c, name)| (name.clone(), rows.iter().map(|r| csv_number(&r[c])).collect()))
        .collect();
    let column = |cols: &[(String, Vec<f64>)], name: &str| cols.iter().position(|(n, _)| n == name);

    // Each row's subject: core has checked `predictions.csv` holds `ipred.len()` rows
    // for each subject in turn.
    let positions: Vec<usize> = fit
        .subjects
        .iter()
        .enumerate()
        .flat_map(|(si, sr)| std::iter::repeat_n(si, sr.ipred.len()))
        .collect();
    let mut occasions: Vec<Vec<u32>> = vec![Vec::new(); fit.subjects.len()];
    if let Some(occ) = column(&cols, "OCC") {
        for (&si, &label) in positions.iter().zip(&cols[occ].1) {
            occasions[si].push(label as u32);
        }
    }
    // The `ID` cells are the subject's text, filled from `subjects` when the table
    // reaches R ([`sdtab_to_dataframe`]); the numbers here are placeholders.
    if let Some(id) = column(&cols, "ID") {
        cols[id].1 = vec![f64::NAN; positions.len()];
    }
    let mut subjects = positions.clone();

    let endpoint_entry = bundle_csv(bundle, ENDPOINT_ROWS_ENTRY)?;
    let r_endpoint_entry = endpoint_entry.is_some();
    if let Some((extra_header, extra_rows)) = endpoint_entry {
        fn cell<'a>(header: &[String], name: &str, row: &'a [String]) -> Option<&'a str> {
            header.iter().position(|h| h == name).map(|c| row[c].as_str())
        }
        let mut seen = vec![0usize; fit.subjects.len()];
        // Since ferx-core #911 core restores a subject's time-to-event rows from its
        // own `predictions_tte.csv`; this entry still carries them for older readers,
        // and fills them only for a bundle written before that.
        let restored: Vec<bool> = fit.subjects.iter().map(|s| !s.tte_rows.is_empty()).collect();
        for row in &extra_rows {
            let si = cell(&extra_header, "SUBJECT", row)
                .and_then(|s| s.parse::<usize>().ok())
                .filter(|&s| (1..=fit.subjects.len()).contains(&s))
                .ok_or_else(|| format!("{ENDPOINT_ROWS_ENTRY}: a row names no subject"))?
                - 1;
            subjects.push(si);
            for (name, values) in &mut cols {
                values.push(if name == "ID" {
                    f64::NAN
                } else {
                    cell(&extra_header, name, row).map_or(f64::NAN, csv_number)
                });
            }
            let is_tte = seen[si] >= fit.subjects[si].discrete_rows.len();
            seen[si] += 1;
            if is_tte && !restored[si] {
                let number = |name: &str| cell(&extra_header, name, row).map_or(f64::NAN, csv_number);
                fit.subjects[si].tte_rows.push(ferx_core::types::TteObsDiagnostic {
                    cmt: number("CMT") as usize,
                    time: number("TIME"),
                    // ferx-core #3586: the sdtab has no engine-clock column, so a
                    // bundle old enough to need this path reads NaN, as core's own
                    // loader does for a `predictions_tte.csv` written before #3586.
                    model_time: number("MODEL_TIME"),
                    dv: number("DV"),
                    coxsnell: number("COXSNELL"),
                    martingale: number("MARTINGALE"),
                    deviance: number("DEVIANCE"),
                    pit: number("PIT"),
                    // ferx-core #1889: a bundle old enough to need this path
                    // predates TTE npde, so the column is absent and reads NaN.
                    npde: number("NPDE"),
                    // ferx-core #3591: blank in a bundle written before `ROW`.
                    row: data_row(number("ROW")),
                });
            }
        }
    } else if fit.subjects.iter().any(|s| !s.discrete_rows.is_empty() || has_tte_rows(s)) {
        // The discrete and time-to-event rows below are filled as core's
        // `append_discrete_rows` / `append_tte_rows` fill them. Core's sdtab fills
        // MIXNUM there with the class a `[simulation]` population was drawn under,
        // which no fit this package makes has, or, under `[output] MIXNUM` on a
        // `[mixture]` model, the subject's fitted MIXEST (ferx-core #2784): the class
        // that column carries on the subject's Gaussian rows in a bundle written since
        // #2784. A MIXNUM column here is that `[output]` column, so it takes the
        // fitted class, and is blank on a model without classes. (A bundle written
        // before #2784 echoes the data column on its Gaussian rows, so its rebuilt
        // rows can disagree with them; only one development build wrote such a
        // bundle without this entry.)
        let mixnum = |sr: &SubjectResult| sr.mixest.map_or(f64::NAN, |k| k as f64);
        if column(&cols, "CMT").is_none() {
            // Each Gaussian row's compartment, as core's sdtab takes it from the
            // data's `obs_cmts`; 1, core's own fallback, without the data.
            let obs_cmts = population.filter(|p| p.subjects.len() == fit.subjects.len());
            let mut seen = vec![0usize; fit.subjects.len()];
            let cmt: Vec<f64> = positions
                .iter()
                .map(|&si| {
                    let j = seen[si];
                    seen[si] += 1;
                    obs_cmts
                        .and_then(|p| p.subjects[si].obs_cmts.get(j))
                        .map_or(1.0, |&c| c as f64)
                })
                .collect();
            let at = column(&cols, "PRED").unwrap_or(cols.len());
            cols.insert(at, ("CMT".to_string(), cmt));
        }
        // Core writes `ROW` into `predictions.csv` only when a Gaussian row has one
        // (ferx-core #3591), so a model without Gaussian rows needs the column added
        // for the rows below, last, where core's header puts it (#874 review 1,
        // finding 3).
        let has_row = |sr: &SubjectResult| {
            sr.discrete_rows.iter().any(|d| d.row.is_some())
                || sr.tte_rows.iter().any(|t| t.row.is_some())
        };
        if column(&cols, "ROW").is_none() && fit.subjects.iter().any(has_row) {
            cols.push(("ROW".to_string(), vec![f64::NAN; positions.len()]));
        }
        for (si, sr) in fit.subjects.iter().enumerate() {
            for d in &sr.discrete_rows {
                subjects.push(si);
                for (name, values) in &mut cols {
                    values.push(match name.as_str() {
                        "ID" => f64::NAN,
                        "CMT" => d.cmt as f64,
                        "TIME" => d.time,
                        "DV" => d.dv,
                        "PRED" => d.pred,
                        "IPRED" => d.ipred,
                        "IWRES" => d.iwres,
                        "ROW" => row_number(d.row),
                        "EBE_OFV" => sr.ofv_contribution,
                        "MIXNUM" => mixnum(sr),
                        _ => f64::NAN,
                    });
                }
            }
        }
        // A core-written bundle's time-to-event rows, which core restores since
        // ferx-core #911, after every discrete row.
        if fit.subjects.iter().any(has_tte_rows) {
            let n = cols.first().map_or(0, |(_, v)| v.len());
            for name in ferx_core::io::output::TTE_RESIDUAL_COLUMNS {
                if column(&cols, name).is_none() {
                    cols.push((name.to_string(), vec![f64::NAN; n]));
                }
            }
            for (si, sr) in fit.subjects.iter().enumerate() {
                for t in &sr.tte_rows {
                    subjects.push(si);
                    for (name, values) in &mut cols {
                        values.push(match name.as_str() {
                            "ID" => f64::NAN,
                            "CMT" => t.cmt as f64,
                            "TIME" => t.time,
                            "DV" => t.dv,
                            "ROW" => row_number(t.row),
                            "EBE_OFV" => sr.ofv_contribution,
                            "MIXNUM" => mixnum(sr),
                            "COXSNELL" => t.coxsnell,
                            "MARTINGALE" => t.martingale,
                            "DEVIANCE" => t.deviance,
                            "PIT" => t.pit,
                            _ => f64::NAN,
                        });
                    }
                }
            }
        }
    }
    // A bundle core wrote, without R's endpoint-rows entry, whose data came with it:
    // every cell core's own sdtab writes on an endpoint row (`TAD`, `TAFD` and `OCC`
    // are read off the subject's doses and occasions, ferx-core #3586) comes from it,
    // by name, so the rows read as core reads them; without the data they stay as
    // filled above. A column core's table has and `predictions.csv` lacks (core never
    // writes `TAFD` there, and `TAD` only for a lag, `[derived]` or `[output]` model)
    // is taken whole, every row from core, Gaussian-only bundles included. A bundle R
    // wrote carries every such column already, so nothing is added to it.
    if !r_endpoint_entry {
        if let Some(pop) = population.filter(|p| p.subjects.len() == fit.subjects.len()) {
            let core = ferx_core::io::output::sdtab(fit, pop);
            let n_rows = cols.first().map_or(0, |(_, v)| v.len());
            if core.iter().all(|(_, v)| v.len() == n_rows) {
                let n_gaussian = positions.len();
                for (name, values) in &mut cols {
                    if name == "ID" {
                        continue;
                    }
                    if let Some((_, theirs)) = core.iter().find(|(c, _)| c == name) {
                        values[n_gaussian..].copy_from_slice(&theirs[n_gaussian..]);
                    }
                }
                for (name, theirs) in core {
                    if column(&cols, &name).is_none() {
                        cols.push((name, theirs));
                    }
                }
            }
        }
    }
    Ok((cols, subjects, occasions))
}

/// A `ROW` cell (ferx-core #3591) as a data-file row: `None` for a blank one.
fn data_row(cell: f64) -> Option<usize> {
    (cell.is_finite() && cell >= 1.0).then_some(cell as usize)
}

/// A data-file row as a `ROW` cell: NaN (blank) for none.
fn row_number(row: Option<usize>) -> f64 {
    row.map_or(f64::NAN, |r| r as f64)
}

/// Whether `subject` holds time-to-event rows.
fn has_tte_rows(subject: &SubjectResult) -> bool {
    !subject.tte_rows.is_empty()
}

/// The bundle's model, parsed and laid out on the fit's bindings as the fitted one was,
/// or `None` when it is not the fitted text, does not parse here or does not lay out.
fn loaded_model(fit: &FitResult, model_text: &str) -> Option<ferx_core::ParsedModel> {
    if fit
        .model_hash
        .as_deref()
        .is_some_and(|h| h != ferx_core::io::hash::sha256_bytes(model_text.as_bytes()))
    {
        return None;
    }
    let mut parsed = ferx_core::parser::model_parser::parse_full_model(model_text).ok()?;
    bind_layout_from_fit(&mut parsed, model_text, &fit.data_bindings).ok()?;
    Some(parsed)
}

/// `fit$individual_estimates` for a loaded fit, which needs the bundle's data and its
/// model. `NULL` without them: the rest of the fit does not depend on them.
fn loaded_individual_estimates(
    fit: &FitResult,
    population: Option<&Population>,
    model: Option<&CompiledModel>,
) -> Robj {
    let (Some(population), Some(model)) = (
        population.filter(|p| p.subjects.len() == fit.subjects.len()),
        model,
    ) else {
        return r_null();
    };
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        build_individual_estimates(fit, population, model)
    }))
    .unwrap_or_else(|_| r_null())
}

/// A fit's level bindings as `fit$theta_levels`'s model-free columns, block by block
/// in name order. `ferx_load_fit()` lays them out on the model.
fn level_bindings_frame(levels: &LevelBindings) -> Robj {
    let sorted: std::collections::BTreeMap<_, _> = levels.iter().collect();
    let (mut block, mut index, mut label, mut group, mut contrast) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for (name, b) in sorted {
        for (i, l) in b.labels.iter().enumerate() {
            block.push(name.clone());
            index.push(i as i32 + 1);
            label.push(l.clone());
            group.push(b.groups.get(i).map_or(i32::MIN, |g| *g as i32));
            contrast.push(level_contrast_token(b.contrast).to_string());
        }
    }
    let n = block.len();
    finish_df(
        vec![
            ("block", block.into()),
            ("index", index.into()),
            ("label", label.into()),
            ("group", group.into()),
            ("contrast", contrast.into()),
        ],
        n,
    )
}

/// What the fit list relies on and core's loader leaves unchecked.
fn check_loaded_fit(fit: &FitResult) -> std::result::Result<(), String> {
    let refuse = |why: String| Err(format!("cannot read this .fitrx bundle: {why}"));
    // The draws reach R flat, so a ragged pool would shift every later draw.
    if let Some(rows) = fit.sir_resamples_packed.as_ref().filter(|r| !r.is_empty()) {
        let width = rows[0].len();
        if width == 0 || rows.iter().any(|r| r.len() != width) {
            return refuse("`sir.resamples_packed` rows are empty or differ in length".into());
        }
    }
    // R carries these by theta name, so an index past the thetas would silently
    // drop a level the fit held, which would then report a standard error.
    if let Some(k) = fit.profiled_levels_at_bound.iter().find(|&&k| k >= fit.theta.len()) {
        return refuse(format!(
            "`profiled_levels_at_bound` names theta index {k}, and the fit has {} thetas",
            fit.theta.len()
        ));
    }
    for level in &fit.ebe_kappas_by_level {
        for k in &level.kappa_names {
            let at = fit
                .kappa_names
                .iter()
                .position(|n| n == k)
                .and_then(|i| fit.kappa_levels.get(i));
            if at != Some(&level.level) {
                return refuse(format!(
                    "iov.levels names kappa `{k}` at level `{}`, but iov.kappa_levels puts it \
                     at {}",
                    level.level,
                    at.map_or("no level".to_string(), |l| format!("`{l}`"))
                ));
            }
        }
    }
    Ok(())
}

/// Read a `.fitrx` bundle with ferx-core's loader and build the list a fresh fit
/// returns from it, through the same [`fit_view_to_list`] (ferx-r #711).
///
/// The fit reads its `sdtab` and occasions from the rows the bundle records, so a
/// bundle with no `data.csv` loads, and `individual_estimates` is `NULL` then. What
/// needs the model file (`cov_labels`, `theta_levels`) is left to the caller, which has
/// staged it and turns a failure into a warning; `model_structure` is `NULL` when the
/// model does not lay out here.
///
/// @param bundle The bundle's bytes.
/// @return A list: `fit` (the fit list), `model_text`, `data_csv` (raw, or NULL),
///   `interface_extras` and `trace_csv` (text, or NULL), `levels` (the level
///   bindings), and what [`prepare_bundle`] dropped: `dropped_scoring` and
///   `dropped_sir` (the unknown keys) and `dropped_iov_occasion` (JSON, or NULL).
/// @export
#[extendr]
fn ferx_rust_load_fit(bundle: Raw) -> List {
    entry(move || {
        use ferx_core::io::fitrx::{load_fit_from_bytes, load_fit_from_bytes_without_population};
        let bytes = bundle.as_slice();
        // Re-reading `data.csv` parses the bundled model to learn its columns, which
        // a `[covariate_nn]` model fails in a build without `nn`. That costs the
        // fields read from the data, not the fit.
        let prepared = prepare_bundle(bytes)?;
        let for_core = prepared.bytes.as_deref().unwrap_or(bytes);
        let loaded = load_fit_from_bytes(for_core)
            .or_else(|_| load_fit_from_bytes_without_population(for_core))
            .map_err(|e| format!("cannot read this .fitrx bundle: {e}"))?;
        let mut fit = loaded.fit;
        restore_subject_ids(&mut fit, prepared.escapes);
        check_loaded_fit(&fit)?;
        let (sdtab, sdtab_subjects, occasions) = recorded_rows(bytes, &mut fit, loaded.population.as_ref())?;
        let parsed = loaded_model(&fit, &loaded.model_source);
        let model = parsed.as_ref().map(|p| &p.model);
        let individual_estimates =
            loaded_individual_estimates(&fit, loaded.population.as_ref(), model);
        let view = FitView {
            sdtab,
            sdtab_subjects,
            occasions,
            individual_estimates,
            theta_levels: r_null(),
            covariate_stats: covariate_stats_to_r(&fit.data_bindings.covariate_stats),
            cov_fixed: fit.cov_fixed.clone(),
            cov_labels: Vec::new(),
            model_structure: model.map_or_else(r_null, model_structure_list),
            bundle: r_null(),
            bundle_error: r_null(),
        };
        let levels = level_bindings_frame(&fit.data_bindings.levels);
        let extras: Robj = fit.interface_extras.clone().map_or_else(r_null, Robj::from);
        let trace_csv: Robj = fit.trace_csv.clone().map_or_else(r_null, Robj::from);
        let data_csv: Robj = bundle_entry(bytes, "data.csv")?
            .map_or_else(r_null, |d| Raw::from_bytes(&d).into());
        let list = fit_view_to_list(&fit, view)?;
        Ok(list!(
            fit = list,
            model_text = loaded.model_source,
            data_csv = data_csv,
            interface_extras = extras,
            trace_csv = trace_csv,
            levels = levels,
            dropped_scoring = prepared.dropped_scoring,
            dropped_sir = prepared.dropped_sir,
            dropped_iov_occasion = prepared.dropped_iov_occasion.map_or_else(r_null, Robj::from)
        ))
    })
}

/// The JSON text of top-level `fit.json` keys of a bundle, `NA` for a key it lacks.
/// `ferx_load_fit()` keeps a bundle's level bindings this way when they cannot be laid
/// out on its model file (ferx-r #531).
///
/// @param bundle The bundle's bytes.
/// @param keys The keys to read.
/// @return A character vector parallel to `keys`.
/// @export
#[extendr]
fn ferx_rust_fitrx_wire_keys(bundle: Raw, keys: Vec<String>) -> Strings {
    entry(move || {
        let bytes = bundle_entry(bundle.as_slice(), "fit.json")?
            .ok_or_else(|| "the bundle has no fit.json".to_string())?;
        let wire: serde_json::Value = serde_json::from_slice(&bytes)
            .map_err(|e| format!("fit.json: {e}"))?;
        Ok(keys
            .iter()
            .map(|k| wire.get(k).map_or(Rstr::na(), |v| Rstr::from(v.to_string())))
            .collect())
    })
}

/// A fit's BIC under one of `model_selection::bic()`'s four penalty conventions, read
/// off the fit's bundle: core's `ofv_data + penalty` (ferx-r #889).
///
/// @param bundle The bundle's bytes.
/// @param bic_type `"mixed"`, `"fixed"`, `"iiv"` or `"random"`, core's `BicType`
///   spelling.
/// @return The BIC; `NaN` where core reports no penalty.
/// @export
#[extendr]
fn ferx_rust_bic(bundle: Raw, bic_type: &str) -> f64 {
    entry(move || {
        let kind: ferx_core::model_selection::BicType =
            serde_json::from_value(serde_json::Value::from(bic_type))
                .map_err(|e| format!("ferx_bic: {e}"))?;
        let fit = read_bundle_fit(bundle.as_slice())?.fit;
        Ok(ferx_core::model_selection::bic(&fit, kind))
    })
}

/// Set a bundle's `interface_extras.json`, the fields only this interface reads.
///
/// @param bundle The bundle's bytes.
/// @param extras The entry's JSON text.
/// @return The new bundle's bytes.
/// @export
#[extendr]
fn ferx_rust_bundle_with_extras(bundle: Raw, extras: &str) -> Raw {
    entry(move || {
        let bytes =
            ferx_core::io::fitrx::bundle_with_interface_extras(bundle.as_slice(), Some(extras))
                .map_err(|e| e.to_string())?;
        Ok(Raw::from_bytes(&bytes))
    })
}

/// Add `data.csv` to a bundle, after core checks it against the fit's `data_hash`.
///
/// @param bundle The bundle's bytes.
/// @param data The data file's bytes.
/// @param name What a refusal calls them.
/// @return The new bundle's bytes.
/// @export
#[extendr]
fn ferx_rust_bundle_with_data(bundle: Raw, data: Raw, name: &str) -> Raw {
    entry(move || {
        let bytes =
            ferx_core::io::fitrx::bundle_with_data(bundle.as_slice(), data.as_slice(), name)
                .map_err(|e| e.to_string())?;
        Ok(Raw::from_bytes(&bytes))
    })
}

/// Move a staged file onto `to`, replacing a file already there, in one step.
/// `std::fs::rename` promises that on every platform, where R's `file.rename()` leaves
/// it to the system call; `file.copy()` would replace but could stop halfway.
///
/// @param from The staged file, on the same volume as `to`.
/// @param to The path it replaces.
/// @return `NULL`, invisibly.
/// @export
#[extendr]
fn ferx_rust_replace_file(from: &str, to: &str) {
    entry(move || {
        std::fs::rename(from, to).map_err(|e| format!("cannot move the file into place at {to}: {e}"))
    })
}

/// A bundle as a file holds it: readable by ferx-core's loader, and so by the CLI,
/// where a line break in a subject ID would otherwise split a row. The CLI shows such
/// an ID with the escape in place of the break; `ferx_load_fit()` restores it.
///
/// @param bundle The bundle's bytes.
/// @return The new bundle's bytes, the same ones when nothing needs escaping.
/// @export
#[extendr]
fn ferx_rust_bundle_for_file(bundle: Raw) -> Raw {
    entry(move || {
        let bytes = bundle.as_slice();
        let (_, changes) = line_break_changes(bytes)?;
        if changes.is_empty() {
            return Ok(Raw::from_bytes(bytes));
        }
        Ok(Raw::from_bytes(&bundle_with_entries(bytes, &changes)?))
    })
}

/// A bundle without its `data.csv`, for a save that did not ask for the data.
///
/// @param bundle The bundle's bytes.
/// @return The new bundle's bytes.
/// @export
#[extendr]
fn ferx_rust_bundle_without_data(bundle: Raw) -> Raw {
    entry(move || {
        let changes = HashMap::from([("data.csv".to_string(), None)]);
        Ok(Raw::from_bytes(&bundle_with_entries(bundle.as_slice(), &changes)?))
    })
}

/// A bundle whose sdtab entries hold `sdtab`, for a step that adds columns to the
/// table, as `ferx_calc_npde()` does. The rows must be the fit's.
///
/// @param bundle The bundle's bytes.
/// @param sdtab The table as a list of columns: numeric, and `ID` the subjects' text (#786).
/// @return The new bundle's bytes.
/// @export
#[extendr]
fn ferx_rust_bundle_with_sdtab(bundle: Raw, sdtab: List) -> Raw {
    entry(move || {
        let bytes = bundle.as_slice();
        let read = read_bundle_fit(bytes)?;
        let mut fit = read.fit.clone();
        // A bundle written before ferx-core #911 keeps its time-to-event rows only
        // in the glue's entry. Only `fit` is wanted here, not the rows.
        recorded_rows(bytes, &mut fit, None)?;
        // `ID` is the subjects' text (#786), which `sdtab_entries` writes from the
        // fit, so its cells are not read here.
        let columns = sdtab
            .iter()
            .map(|(name, column)| {
                if name == "ID" {
                    return Ok((name.to_string(), vec![f64::NAN; column.len()]));
                }
                column
                    .as_real_vector()
                    .map(|values| (name.to_string(), values))
                    .ok_or_else(|| format!("internal: sdtab column `{name}` is not numeric"))
            })
            .collect::<std::result::Result<Vec<_>, _>>()?;
        // A time-to-event row's NPDE (ferx-core #1889) also goes where core keeps
        // it, `TteObsDiagnostic::npde`, so core's own `predictions_tte.csv` carries
        // it as a fit with `npde_nsim > 0` writes it, for core's reader and the CLI.
        let base = match tte_npde_into_fit(&mut fit, &columns) {
            true => std::borrow::Cow::Owned(rewritten_bundle(&fit, &read)?),
            false => std::borrow::Cow::Borrowed(bytes),
        };
        let changes = sdtab_entries(&fit, &columns)?;
        Ok(Raw::from_bytes(&bundle_with_entries(&base, &changes)?))
    })
}

/// Copy the sdtab's `NPDE` cells on the time-to-event rows into the fit's
/// `tte_rows` (ferx-core #1889). Those rows come after every Gaussian and
/// discrete row, each subject's in `tte_rows` order, as `sdtab_entries` lays
/// them out. False, and nothing changed, when the table has no `NPDE` column,
/// no time-to-event row, or the same scores the fit already holds.
fn tte_npde_into_fit(fit: &mut FitResult, columns: &[(String, Vec<f64>)]) -> bool {
    let Some((_, npde)) = columns.iter().find(|(name, _)| name == "NPDE") else {
        return false;
    };
    let mut at: usize = fit
        .subjects
        .iter()
        .map(|s| s.ipred.len() + s.discrete_rows.len())
        .sum();
    let mut changed = false;
    for subject in &mut fit.subjects {
        for row in &mut subject.tte_rows {
            let Some(&v) = npde.get(at) else { return false };
            // Any NaN is "no score": R's NA_real_ is a NaN with its own payload,
            // which never equals core's bit for bit (#754 review, finding 4).
            let same = v.to_bits() == row.npde.to_bits() || (v.is_nan() && row.npde.is_nan());
            if !same {
                row.npde = v;
                changed = true;
            }
            at += 1;
        }
    }
    changed
}

/// `bundle` rewritten with a NaN in the fit's gradient, which no test can get from a
/// fit on demand: the path a fit with one takes to its bytes ([`writable_fit`]).
///
/// @param bundle The bundle's bytes; the fit must report a gradient.
/// @return The new bundle's bytes.
/// @export
#[extendr]
fn ferx_rust_test_nan_gradient_bundle(bundle: Raw) -> Raw {
    entry(move || {
        let bytes = bundle.as_slice();
        let read = read_bundle_fit(bytes)?;
        let mut fit = read.fit.clone();
        fit.final_gradient
            .as_mut()
            .and_then(|g| g.first_mut())
            .map(|v| *v = f64::NAN)
            .ok_or("internal: the fit reports no gradient")?;
        Ok(Raw::from_bytes(&rewritten_bundle(&fit, &read)?))
    })
}

/// A bundle without the fit's optimizer trace, for a background job whose caller did
/// not ask for one (`ferx_collect()`).
///
/// @param bundle The bundle's bytes.
/// @return The new bundle's bytes.
/// @export
#[extendr]
fn ferx_rust_bundle_without_trace(bundle: Raw) -> Raw {
    entry(move || {
        let bytes = bundle.as_slice();
        let read = read_bundle_fit(bytes)?;
        let mut fit = read.fit.clone();
        fit.trace_path = None;
        fit.trace_csv = None;
        Ok(Raw::from_bytes(&rewritten_bundle(&fit, &read)?))
    })
}

/// The fit's `profiled_blocks` (ferx-core #1065) from the `fit_bindings` list
/// `.ferx_fit_binding_args()` builds; empty when the entry is absent.
fn profiled_blocks_from_r(r: &List) -> std::result::Result<Vec<String>, String> {
    match r.iter().find(|(k, _)| *k == "profiled_blocks") {
        None => Ok(Vec::new()),
        Some((_, v)) if v.is_null() => Ok(Vec::new()),
        Some((_, v)) => v.as_string_vector().ok_or_else(|| {
            "internal: `fit_bindings$profiled_blocks` is not a character vector".to_string()
        }),
    }
}

/// The `[fit_options]` token of the estimator a fit's covariance step ran
/// (`r` / `s` / `rsr`), or "" when it produced no matrix (ferx-core #1382).
fn covariance_method_label(m: Option<ferx_core::types::CovarianceMethod>) -> &'static str {
    m.map_or("", |m| m.label())
}

/// The keys `ferx_covariance()` replays from the fit: the covariance step's
/// own settings, which `run_covariance` takes from its caller.
const COVARIANCE_STEP_KEYS: [&str; 4] = [
    "covariance_method",
    "fd_hessian_step",
    "analytic_cov_hessian",
    "cov_inner_tol",
];

/// The scoring arguments `ferx_covariance()` passes as engine options on a fit
/// that records no scoring settings (ferx-core #3579); on a fit with a record
/// R edits them into it.
const COVARIANCE_ARGUMENT_KEYS: [&str; 1] = ["mu_referencing"];

/// The SIR arguments `ferx_sir()` passes as engine options on a fit that
/// records neither a SIR nor a scoring record (ferx-core #3579).
const SIR_ARGUMENT_KEYS: [&str; 6] = [
    "sir_samples",
    "sir_resamples",
    "sir_seed",
    "sir_df",
    "sir_scale",
    "sir_keep_samples",
];

/// Apply `[fit_options]` key / value strings to a post-hoc step's options,
/// through the parser `ferx_fit()` uses, so a value is read exactly as the fit
/// read it. `allowed` is the keys the caller may pass; `whose` names where the
/// values came from in a refusal ("the fit's", "the argument").
fn apply_option_strings(
    opts: &mut FitOptions,
    entry_point: &str,
    whose: &str,
    allowed: &[&str],
    keys: &[String],
    values: &[String],
) -> std::result::Result<(), String> {
    if keys.len() != values.len() {
        return Err(format!(
            "internal: {} {entry_point} option keys but {} values",
            keys.len(),
            values.len()
        ));
    }
    for (k, v) in keys.iter().zip(values) {
        if !allowed.contains(&k.as_str()) {
            return Err(format!("internal: `{k}` is not an option {entry_point} takes here"));
        }
        match ferx_core::parser::model_parser::apply_fit_option(opts, k, v) {
            Ok(true) => {}
            Ok(false) => return Err(format!("internal: the engine does not know `{k}`")),
            Err(e) => return Err(format!("{entry_point}: {whose} `{k}`: {e}")),
        }
    }
    Ok(())
}

/// The fit's `profiled_levels_at_bound` (ferx-core #2112) from the `fit_bindings`
/// list, as the engine's θ indices: R carries the held levels by name. Empty
/// when the entry is absent; a name that is not one of the fit's θ is refused
/// rather than dropped, since the level it meant would then report an SE.
fn profiled_levels_at_bound_from_r(
    r: &List,
    theta_names: &[String],
) -> std::result::Result<Vec<usize>, String> {
    let names = match r.iter().find(|(k, _)| *k == "profiled_levels_at_bound") {
        None => return Ok(Vec::new()),
        Some((_, v)) if v.is_null() => return Ok(Vec::new()),
        Some((_, v)) => v.as_string_vector().ok_or_else(|| {
            "internal: `fit_bindings$profiled_levels_at_bound` is not a character vector"
                .to_string()
        })?,
    };
    let mut held = names
        .iter()
        .map(|n| {
            theta_names.iter().position(|t| t == n).ok_or_else(|| {
                format!("fit$profiled_levels_at_bound names `{n}`, which is not one of the fit's thetas")
            })
        })
        .collect::<std::result::Result<Vec<_>, _>>()?;
    held.sort_unstable();
    Ok(held)
}

/// The fit's `held_at_bound` (ferx-core #2797) from the `held_*` columns of the
/// `fit_bindings` list, rebuilt as the engine's entries. R's table has no packed
/// index, so it is found again: a θ's is its index, and any other's is the
/// coordinate the engine names the same (`coordinate_names`, which named it in
/// the first place); for a `[mixture]` override (#2809), which R labels
/// `ETA_CL (class 2)`, that name is rebuilt from its kind, index and class.
/// Empty when the columns are absent. A row that names no
/// coordinate of the model is refused rather than dropped, since the draws would
/// then scatter what the fit held.
fn held_at_bound_from_r(
    r: &List,
    params: &ModelParameters,
) -> std::result::Result<Vec<ferx_core::HeldAtBound>, String> {
    let cols: HashMap<&str, Robj> = r.iter().collect();
    let strings = |name: &str| -> std::result::Result<Vec<String>, String> {
        match cols.get(name) {
            None => Ok(Vec::new()),
            Some(v) if v.is_null() => Ok(Vec::new()),
            Some(v) => v.as_string_vector().ok_or_else(|| {
                format!("internal: `fit_bindings${name}` is not a character vector")
            }),
        }
    };
    let names = strings("held_parameter")?;
    let kinds = strings("held_kind")?;
    let reasons = strings("held_reason")?;
    let index: Vec<i32> = match cols.get("held_index") {
        None => Vec::new(),
        Some(v) if v.is_null() => Vec::new(),
        Some(v) => v.as_integer_vector().ok_or_else(|| {
            "internal: `fit_bindings$held_index` is not an integer vector".to_string()
        })?,
    };
    let n = names.len();
    // `held_class` (#2809): NA for a base parameter. A fit list from before the
    // column existed has none, and every row is then a base parameter.
    let class: Vec<i32> = match cols.get("held_class") {
        None => vec![i32::MIN; n],
        Some(v) if v.is_null() => vec![i32::MIN; n],
        Some(v) => v.as_integer_vector().ok_or_else(|| {
            "internal: `fit_bindings$held_class` is not an integer vector".to_string()
        })?,
    };
    if kinds.len() != n || reasons.len() != n || index.len() != n || class.len() != n {
        return Err("internal: the `fit_bindings$held_*` columns are not parallel".to_string());
    }
    let coords = ferx_core::estimation::parameterization::coordinate_names(params);
    (0..n)
        .map(|i| {
            let refuse = |why: &str| {
                format!("fit$held_at_bound row {} (`{}`): {why}", i + 1, names[i])
            };
            let kind = match kinds[i].as_str() {
                "theta" => ParameterKind::Theta,
                "omega" => ParameterKind::Omega,
                "sigma" => ParameterKind::Sigma,
                "kappa" => ParameterKind::Kappa,
                other => return Err(refuse(&format!("`{other}` is not a parameter family"))),
            };
            let idx = usize::try_from(index[i] - 1)
                .map_err(|_| refuse("its index is not a positive integer"))?;
            // R's NA_integer_ arrives as i32::MIN: a base parameter.
            let class = match class[i] {
                i32::MIN => None,
                c => Some(
                    usize::try_from(c)
                        .ok()
                        .filter(|&c| c >= 1)
                        .ok_or_else(|| refuse("its class is not a positive integer"))?,
                ),
            };
            // The engine's name for the coordinate. R labels a `[mixture]`
            // override `ETA_CL (class 2)`, as `cov_matrix` does; the engine
            // names it `<base>_MIX<k>` after the base its kind + index name,
            // with `coordinate_names`' fallbacks.
            let name = match class {
                None => names[i].clone(),
                Some(c) => {
                    let named = |v: &[String]| v.get(idx).filter(|s| !s.is_empty()).cloned();
                    let base = match kind {
                        ParameterKind::Omega => named(&params.omega.eta_names)
                            .unwrap_or_else(|| format!("OMEGA({},{})", idx + 1, idx + 1)),
                        ParameterKind::Sigma => named(&params.sigma.names)
                            .unwrap_or_else(|| format!("SIGMA({})", idx + 1)),
                        _ => return Err(refuse("only an omega or sigma has a class override")),
                    };
                    format!("{base}_MIX{c}")
                }
            };
            let packed_index = if kind == ParameterKind::Theta {
                (idx < params.theta.len())
                    .then_some(idx)
                    .ok_or_else(|| refuse("the model has no such theta"))?
            } else {
                let mut at = coords.iter().enumerate().filter(|(_, c)| **c == name);
                match (at.next(), at.next()) {
                    (Some((p, _)), None) => p,
                    _ => return Err(refuse("it names no single coordinate of the model")),
                }
            };
            let reason = match reasons[i].as_str() {
                "profiled_bound" => HeldReason::ProfiledBound,
                "collapsed_at_guard" => HeldReason::CollapsedAtGuard,
                // As core reads a reason it does not know (#2817): still held.
                _ => HeldReason::Unknown,
            };
            Ok(ferx_core::HeldAtBound {
                name,
                kind,
                index: idx,
                packed_index,
                reason,
                class,
            })
        })
        .collect()
}

/// θ indices as the θ names R carries them by (`profiled_levels_at_bound`).
fn theta_names_at(theta_names: &[String], idx: &[usize]) -> Vec<String> {
    idx.iter()
        .filter_map(|&k| theta_names.get(k).cloned())
        .collect()
}

/// An R integer as R prints it: `NA_integer_` arrives as `i32::MIN`.
fn r_int_text(v: i32) -> String {
    if v == i32::MIN {
        "NA".to_string()
    } else {
        v.to_string()
    }
}

/// Rebuild a fit's [`LevelBindings`] from the flattened `fit$theta_levels`
/// columns. Refuses a table whose columns are not parallel, whose indices within
/// a block are not exactly 1..n, whose labels repeat within a block, whose
/// contrast varies within a block, or whose group is missing or negative: each
/// would bind the design against a layout the fit never had. A repeated label
/// is caught here because the engine would otherwise report the level it
/// displaced as one the fit never observed, which names the wrong cause.
fn level_bindings_from_r(
    block: &[String],
    index: &[i32],
    label: &[String],
    group: &[i32],
    contrast: &[String],
) -> std::result::Result<LevelBindings, String> {
    const WHAT: &str = "the fit's theta level bindings (`fit$theta_levels`)";
    let n = block.len();
    if [index.len(), label.len(), group.len(), contrast.len()]
        .iter()
        .any(|&m| m != n)
    {
        return Err(format!(
            "{WHAT} are malformed: the block, index, label, group and contrast columns have \
             {n}, {}, {}, {} and {} rows; they must be parallel",
            index.len(),
            label.len(),
            group.len(),
            contrast.len()
        ));
    }
    // Rows grouped by block, in first-seen order.
    let mut names: Vec<&str> = Vec::new();
    let mut rows: HashMap<&str, Vec<usize>> = HashMap::new();
    for (r, b) in block.iter().enumerate() {
        if !rows.contains_key(b.as_str()) {
            names.push(b.as_str());
        }
        rows.entry(b.as_str()).or_default().push(r);
    }
    let mut out = LevelBindings::new();
    for name in names {
        let mut members = rows.remove(name).unwrap_or_default();
        members.sort_by_key(|&r| index[r]);
        let indices: Vec<i32> = members.iter().map(|&r| index[r]).collect();
        if indices.iter().enumerate().any(|(i, &k)| k != i as i32 + 1) {
            return Err(format!(
                "{WHAT} are malformed: block `{name}` has the level indices [{}]; they must be \
                 exactly 1..{}",
                indices.iter().map(|&k| r_int_text(k)).collect::<Vec<_>>().join(", "),
                members.len()
            ));
        }
        for (i, &r) in members.iter().enumerate() {
            if let Some(&first) = members[..i].iter().find(|&&p| label[p] == label[r]) {
                return Err(format!(
                    "{WHAT} are malformed: block `{name}` gives the label `{}` to levels {} and \
                     {}; each level has its own label",
                    label[r], index[first], index[r]
                ));
            }
        }
        let tokens: Vec<&str> = members.iter().map(|&r| contrast[r].as_str()).collect();
        if tokens.iter().any(|t| *t != tokens[0]) {
            return Err(format!(
                "{WHAT} are malformed: block `{name}` mixes the contrasts {:?}; a block has one",
                tokens
            ));
        }
        let contrast = level_contrast_from_token(tokens[0])?;
        let mut groups = Vec::with_capacity(members.len());
        for &r in &members {
            let g = group[r];
            // R's NA_integer_ arrives as i32::MIN, which the sign test catches.
            if g < 0 {
                return Err(format!(
                    "{WHAT} are malformed: block `{name}` level {} has the group {}; groups \
                     are non-negative integers",
                    index[r],
                    r_int_text(g)
                ));
            }
            groups.push(g as usize);
        }
        out.insert(
            name.to_string(),
            LevelBinding {
                labels: members.iter().map(|&r| label[r].clone()).collect(),
                groups,
                contrast,
            },
        );
    }
    Ok(out)
}

/// `fit$covariate_stats` as the glue hands it to R: the `[covariate_model]`
/// statistics the fit was bound with (ferx-r #412), one entry per covariate
/// sorted by name, `levels` a list of numeric vectors. Empty for a model that
/// states no statistic symbolically. R builds the frame through
/// `.ferx_covariate_stats_frame()`, the constructor `ferx_load_fit()` uses too.
fn covariate_stats_to_r(stats: &HashMap<String, CovariateSummary>) -> Robj {
    let mut names: Vec<&String> = stats.keys().collect();
    names.sort();
    let column = |f: fn(&CovariateSummary) -> f64| -> Robj {
        names.iter().map(|n| f(&stats[*n])).collect::<Vec<f64>>().into()
    };
    List::from_pairs(vec![
        ("covariate", names.iter().map(|n| n.to_string()).collect::<Vec<String>>().into()),
        ("median", column(|s| s.median)),
        ("mean", column(|s| s.mean)),
        ("min", column(|s| s.min)),
        ("max", column(|s| s.max)),
        ("mode", column(|s| s.mode)),
        (
            "levels",
            List::from_values(names.iter().map(|n| Robj::from(stats[*n].levels.clone()))).into(),
        ),
    ])
    .into()
}

/// Rebuild a fit's whole [`DataBindings`] from the one `fit_bindings` list
/// `.ferx_fit_binding_args()` builds for every from-fit entry point (the #412
/// review comment: one struct, so the two halves cannot travel apart): the
/// `level_*` columns of `fit$theta_levels`, decoded by
/// [`level_bindings_from_r`], and the `stat_*` columns of
/// `fit$covariate_stats`. A missing column reads as empty. Whether the model
/// needs what the fit carries is core's call (`bind_from_fit`); refused here
/// is only a table no fit could have written: columns that are not parallel,
/// a covariate listed twice, or a statistic that is not a finite number.
fn fit_bindings_from_r(r: &List) -> std::result::Result<DataBindings, String> {
    const WHAT: &str = "the fit's covariate statistics (`fit$covariate_stats`)";
    let cols: HashMap<&str, Robj> = r.iter().collect();
    let col = |name: &str| cols.get(name).cloned().unwrap_or_else(|| Robj::from(()));
    let mistyped = |name: &str, ty: &str| format!("internal: `fit_bindings${name}` is not {ty}");
    let strings = |name: &str| -> std::result::Result<Vec<String>, String> {
        let v = col(name);
        if v.is_null() {
            return Ok(Vec::new());
        }
        v.as_string_vector().ok_or_else(|| mistyped(name, "a character vector"))
    };
    let ints = |name: &str| -> std::result::Result<Vec<i32>, String> {
        let v = col(name);
        if v.is_null() {
            return Ok(Vec::new());
        }
        v.as_integer_vector().ok_or_else(|| mistyped(name, "an integer vector"))
    };
    let reals = |name: &str| -> std::result::Result<Vec<f64>, String> {
        let v = col(name);
        if v.is_null() {
            return Ok(Vec::new());
        }
        v.as_real_vector().ok_or_else(|| mistyped(name, "a double vector"))
    };

    let mut out = DataBindings::default();
    out.levels = level_bindings_from_r(
        &strings("level_block")?,
        &ints("level_index")?,
        &strings("level_label")?,
        &ints("level_group")?,
        &strings("level_contrast")?,
    )?;

    let covariate = strings("stat_covariate")?;
    let median = reals("stat_median")?;
    let mean = reals("stat_mean")?;
    let min = reals("stat_min")?;
    let max = reals("stat_max")?;
    let mode = reals("stat_mode")?;
    let levels_col = col("stat_levels");
    let levels: Vec<Robj> = if levels_col.is_null() {
        Vec::new()
    } else {
        levels_col
            .as_list()
            .ok_or_else(|| mistyped("stat_levels", "a list"))?
            .values()
            .collect()
    };
    let n = covariate.len();
    let lens = [median.len(), mean.len(), min.len(), max.len(), mode.len(), levels.len()];
    if lens.iter().any(|&m| m != n) {
        return Err(format!(
            "{WHAT} are malformed: the covariate, median, mean, min, max, mode and levels \
             columns have {n}, {}, {}, {}, {}, {} and {} rows; they must be parallel",
            lens[0], lens[1], lens[2], lens[3], lens[4], lens[5]
        ));
    }
    for (i, name) in covariate.iter().enumerate() {
        if out.covariate_stats.contains_key(name) {
            return Err(format!(
                "{WHAT} are malformed: covariate `{name}` is listed twice; each covariate has \
                 one row"
            ));
        }
        let stat_levels = if levels[i].is_null() {
            Vec::new()
        } else {
            levels[i].as_real_vector().ok_or_else(|| {
                format!("{WHAT} are malformed: covariate `{name}` has `levels` that are not numeric")
            })?
        };
        let values = [
            ("median", median[i]),
            ("mean", mean[i]),
            ("min", min[i]),
            ("max", max[i]),
            ("mode", mode[i]),
        ];
        let not_finite = values
            .iter()
            .find(|(_, v)| !v.is_finite())
            .map(|(k, _)| *k)
            .or_else(|| stat_levels.iter().any(|v| !v.is_finite()).then_some("levels"));
        if let Some(k) = not_finite {
            return Err(format!(
                "{WHAT} are malformed: covariate `{name}` has a `{k}` that is not a finite number"
            ));
        }
        out.covariate_stats.insert(
            name.clone(),
            CovariateSummary {
                median: median[i],
                mean: mean[i],
                min: min[i],
                max: max[i],
                mode: mode[i],
                levels: stat_levels,
            },
        );
    }
    Ok(out)
}

// -- Helper: parse a single R-side propensity-matching token into an
//    Option<MatchMethod> ("none" → None disables matching). --

fn parse_match_method(
    token: &str,
) -> std::result::Result<Option<ferx_core::MatchMethod>, String> {
    match token.trim().to_lowercase().as_str() {
        "none" | "false" | "" => Ok(None),
        "optimal" | "true" => Ok(Some(ferx_core::MatchMethod::Optimal)),
        "nearest" => Ok(Some(ferx_core::MatchMethod::Nearest)),
        "rank" => Ok(Some(ferx_core::MatchMethod::Rank)),
        other => Err(format!(
            "Unknown match method '{}' — expected one of: none, optimal, nearest, rank",
            other
        )),
    }
}

// -- Helper: parse a single R-side method token into EstimationMethod --
//
// The token goes through ferx-core's own `parse_method_token`, the parser a
// `[fit_options]` `method = ...` line uses, so `ferx_fit(method = ...)` accepts
// exactly the engine's tokens and aliases. The glue used to keep its own copy
// of the token list, which is how `vi` went missing (ferx-r #506); do not
// reintroduce one (`test-method-token.R` fails if a `parse_method` comes back).

fn method_from_token(token: &str) -> std::result::Result<EstimationMethod, String> {
    ferx_core::parser::model_parser::parse_method_token(token)
        .map_err(|e| format!("`method`: {e}"))
}

// -- Helper: rebuild the fitted IOV covariance from R-side arrays --
//
// A `kappa` model draws / conditions on one kappa vector per occasion from
// Omega_IOV, so a fit-derived `ModelParameters` must carry it (ferx-core #1019:
// dropping it panicked `simulate()` deep in the row emitter). `fit$omega_iov` is
// flattened row-major on the R side; an empty vector means "the fit carried none".
fn omega_iov_from_fit(
    model: &CompiledModel,
    omega_iov_flat: &[f64],
    omega_iov_dim: i32,
) -> std::result::Result<Option<OmegaMatrix>, String> {
    let d = omega_iov_dim.max(0) as usize;
    // `dim == 0` is how the R side says "no IOV", and it always sends an empty
    // vector with it. Values arriving under a zero dim mean the two arguments
    // disagree - an argument-order slip in the hand-maintained extendr wrappers
    // would look exactly like this - so refuse rather than silently drop them.
    if d == 0 && !omega_iov_flat.is_empty() {
        return Err(format!(
            "Fit error: omega_iov_dim is 0 but {} omega_iov values were supplied; \
             the dim and the flattened matrix disagree",
            omega_iov_flat.len()
        ));
    }
    let template = match model.default_params.omega_iov.as_ref() {
        Some(t) => t,
        None => {
            // No `kappa` in the model: an IOV block from the fit object would not
            // correspond to anything the engine can index, so reject rather than drop.
            if d > 0 {
                return Err(format!(
                    "Fit error: omega_iov of dim {d} supplied but the model declares no kappa"
                ));
            }
            return Ok(None);
        }
    };
    if d == 0 {
        return Err(format!(
            "Fit error: model declares {} kappa (IOV) but the fit carries no omega_iov; \
             pass a fit that was produced by this model (fit$omega_iov must be present)",
            model.n_kappa
        ));
    }
    if d != template.dim() {
        return Err(format!(
            "Fit error: omega_iov dim {} does not match model ({} expected)",
            d,
            template.dim()
        ));
    }
    if omega_iov_flat.len() != d * d {
        return Err(format!(
            "Fit error: omega_iov length {} does not match dim²={}",
            omega_iov_flat.len(),
            d * d
        ));
    }
    Ok(Some(OmegaMatrix::from_matrix(
        DMatrix::from_row_slice(d, d, omega_iov_flat),
        template.eta_names.clone(),
        template.diagonal,
    )))
}

// -- Helper: materialize ModelParameters from R-side theta/omega/sigma --

// The `A ~ B` label of a `block_sigma` correlation: the two declared sigma
// names joined by `~`, falling back to `SIGMA(i)` when the model named neither.
// One spelling for `fit$residual_correlations$name`, the covariance-matrix
// dimnames and the from-fit refusals, so a message names a correlation exactly
// as the fit object does.
fn residual_correlation_label(sigma_names: &[String], c: &ResidualCorrelation) -> String {
    let nm = |k: usize| {
        sigma_names
            .get(k)
            .filter(|n| !n.is_empty())
            .cloned()
            .unwrap_or_else(|| format!("SIGMA({})", k + 1))
    };
    format!("{} ~ {}", nm(c.sigma_i), nm(c.sigma_j))
}

// The model's `block_sigma` correlations at the fit's values (ferx-core #847),
// the twin of `omega_iov_from_fit`. The (sigma_i, sigma_j) pairing is
// structural and comes from the parsed model; the value is fitted, so taking it
// from the model would rebuild the fit at its declared *initial* correlation
// after the optimizer moved it. `rho` is `fit$residual_correlations$rho` and
// `pairs` the same rows' 1-based `(sigma_i, sigma_j)`, flattened. Each row is
// matched to the declared correlation with that pair, in either orientation,
// never by position: a reordered frame (sorted by name, say) would otherwise
// rebuild each block at another block's rho (#486). A row whose pair the model
// does not declare, a pair given twice and a declared pair with no row are
// refused. An empty `rho` is accepted only when every correlation is `FIX` -
// its fitted value is the declared one by construction; an estimated
// correlation without a fitted value is refused (#480), as is a value outside
// (-1, 1). A FIX-flag vector whose length does not match the correlations
// counts as all free, as in core's own validation and in `fit_result_to_list`.
// Errors carry no prefix; each caller adds its own.
fn residual_correlations_from_fit(
    model: &CompiledModel,
    rho: &[f64],
    pairs: &[i32],
) -> std::result::Result<Vec<ResidualCorrelation>, String> {
    let p = &model.default_params;
    let mut rc = p.residual_correlations.clone();
    let label = |c: &ResidualCorrelation| residual_correlation_label(&p.sigma.names, c);
    if rho.is_empty() {
        let fixed = &p.residual_correlation_fixed;
        let free: Vec<String> = rc
            .iter()
            .enumerate()
            .filter(|&(k, _)| fixed.len() != rc.len() || !fixed[k])
            .map(|(_, c)| label(c))
            .collect();
        if free.is_empty() {
            return Ok(rc);
        }
        let (noun, object, subject, rebuilt_at, held) = if free.len() == 1 {
            (
                "correlation",
                "it",
                "it",
                "the declared initial correlation",
                "this correlation at its declared value",
            )
        } else {
            (
                "correlations",
                "them",
                "they",
                "their declared initial correlations",
                "these correlations at their declared values",
            )
        };
        return Err(format!(
            "the model estimates the block_sigma {noun} {}, but the fit carries no value for \
             {object} (fit$residual_correlations is missing or empty), so {subject} would be \
             rebuilt at {rebuilt_at}. A fit made with ferx 0.3.x or earlier held {held} and \
             predates the field. Re-fit via ferx_fit(model, data).",
            free.join(", ")
        ));
    }
    if rho.len() != rc.len() {
        return Err(format!(
            "fit$residual_correlations has {} row(s), but the model declares {} block_sigma \
             correlation(s)",
            rho.len(),
            rc.len()
        ));
    }
    if pairs.len() != 2 * rho.len() {
        return Err(
            "fit$residual_correlations needs integer sigma_i and sigma_j columns, one pair \
             per rho, to match each row to the model's block_sigma correlation"
                .to_string(),
        );
    }
    // Model index of each row; `None` until a row claims it, to catch a pair
    // given twice.
    let mut row_of: Vec<Option<usize>> = vec![None; rc.len()];
    for (row, (pair, &r)) in pairs.chunks_exact(2).zip(rho.iter()).enumerate() {
        let (a, b) = (pair[0], pair[1]);
        // R's NA_integer_ crosses as i32::MIN, below every valid index.
        let shown = |v: i32| {
            if v == i32::MIN {
                "NA".to_string()
            } else {
                v.to_string()
            }
        };
        let k = rc
            .iter()
            .position(|c| {
                let (i, j) = (c.sigma_i as i64 + 1, c.sigma_j as i64 + 1);
                (i, j) == (a as i64, b as i64) || (j, i) == (a as i64, b as i64)
            })
            .ok_or_else(|| {
                let declared: Vec<String> = rc.iter().map(&label).collect();
                format!(
                    "fit$residual_correlations row {} pairs sigma_i = {}, sigma_j = {}, which \
                     the model does not declare as a block_sigma correlation (it declares {})",
                    row + 1,
                    shown(a),
                    shown(b),
                    declared.join(", ")
                )
            })?;
        if let Some(first) = row_of[k] {
            return Err(format!(
                "fit$residual_correlations rows {} and {} both give the block_sigma \
                 correlation {}",
                first + 1,
                row + 1,
                label(&rc[k])
            ));
        }
        row_of[k] = Some(row);
        if !r.is_finite() || r.abs() >= 1.0 {
            // R's NA_real_ crosses the FFI as a NaN payload; name it as R does.
            let shown = if CanBeNA::is_na(&r) {
                "NA".to_string()
            } else {
                r.to_string()
            };
            return Err(format!(
                "the block_sigma correlation {} has rho = {shown} in \
                 fit$residual_correlations$rho, which must be finite and strictly \
                 between -1 and 1",
                label(&rc[k])
            ));
        }
        rc[k].rho = r;
    }
    // Equal lengths, every row declared and none repeated leave no declared
    // pair without a row; kept so a later change to the checks above cannot
    // silently leave one at its declared value.
    if let Some(k) = row_of.iter().position(Option::is_none) {
        return Err(format!(
            "fit$residual_correlations has no row for the block_sigma correlation {}",
            label(&rc[k])
        ));
    }
    Ok(rc)
}

/// Whether a `params_from_fit` caller reads a `[mixture]` model's per-class
/// Omega/Sigma.
#[derive(Clone, Copy, PartialEq)]
enum MixtureClasses {
    /// Simulate / NPDE / adaptive draw each class's etas and eps from them,
    /// so a fit whose override values cannot be read is refused.
    Read,
    /// Predict / predict_survival read no class matrix (ferx-core
    /// `api/predict.rs` at b259dd10), so a fit without recorded override
    /// values (a `.fitrx` saved before #655) keeps the model file's classes
    /// rather than refusing output that does not depend on them (#676 review).
    NotRead,
}

// `residual_rho` / `residual_rho_pairs` carry the fitted `block_sigma`
// correlations and their sigma pairs; see `residual_correlations_from_fit`.
#[allow(clippy::too_many_arguments)]
fn params_from_fit(
    model: &CompiledModel,
    theta: &[f64],
    omega_flat: &[f64],
    omega_dim: i32,
    sigma: &[f64],
    omega_iov_flat: &[f64],
    omega_iov_dim: i32,
    residual_rho: &[f64],
    residual_rho_pairs: &[i32],
    mixture_overrides: &[f64],
    packed_estimate: &[f64],
    classes: MixtureClasses,
) -> std::result::Result<ModelParameters, String> {
    let template = &model.default_params;

    if theta.len() != template.theta.len() {
        return Err(format!(
            "Fit error: theta length {} does not match model ({} expected)",
            theta.len(),
            template.theta.len()
        ));
    }
    if sigma.len() != template.sigma.values.len() {
        return Err(format!(
            "Fit error: sigma length {} does not match model ({} expected)",
            sigma.len(),
            template.sigma.values.len()
        ));
    }
    let d = omega_dim as usize;
    if d != template.omega.dim() {
        return Err(format!(
            "Fit error: omega dim {} does not match model ({} expected)",
            d,
            template.omega.dim()
        ));
    }
    if omega_flat.len() != d * d {
        return Err(format!(
            "Fit error: omega_flat length {} does not match dim²={}",
            omega_flat.len(),
            d * d
        ));
    }

    // R/Rust both use row-major-from-column-major interchangeably here since
    // the matrix is symmetric in the intended use (covariance); reconstruct
    // via DMatrix::from_row_slice to be explicit.
    let omega_mat = DMatrix::from_row_slice(d, d, omega_flat);
    let omega_iov = omega_iov_from_fit(model, omega_iov_flat, omega_iov_dim)?;
    // ferx-core #847 moved the residual correlations (and their FIX flags)
    // into the parameter set. The pairing comes from the parsed model and
    // the value from the fit; a free correlation the fit carries no value
    // for is refused rather than rebuilt at its declared initial value.
    let residual_correlations =
        residual_correlations_from_fit(model, residual_rho, residual_rho_pairs)
            .map_err(|e| format!("Fit error: {e}"))?;
    // A `[mixture]` model's per-class Omega/Sigma (ferx-core #977/#985) are
    // part of the fit: every class starts from the fitted base Omega/Sigma and
    // each declared override takes its fitted value from `fit$mixture_overrides`
    // (ferx-core #1765). The template's classes hold the model file's values,
    // so carrying them simulated every class at its initial spread (ferx-r
    // #672). ferx-core's rebuild (`mixture_from_overrides`) is crate-private;
    // its public route is `fitted_params_from_result`, the one
    // `ferx_simulate_with_uncertainty()` takes, so it gets the same skeleton.
    let mixture = match template.mixture {
        None => None,
        Some(_) => {
            let skeleton = default_fit_result(
                model,
                theta.to_vec(),
                omega_mat.clone(),
                sigma.to_vec(),
                omega_iov.as_ref().map(|m| m.matrix.clone()),
                None,
                None,
                residual_correlations.clone(),
                (!mixture_overrides.is_empty()).then(|| mixture_overrides.to_vec()),
                (!packed_estimate.is_empty()).then(|| packed_estimate.to_vec()),
            );
            match ferx_core::estimation::uncertainty_samples::fitted_params_from_result(
                &skeleton, model,
            ) {
                Ok(p) => p.mixture,
                Err(_) if classes == MixtureClasses::NotRead => template.mixture.clone(),
                // Coded (E_FIT_INPUT_MISSING / E_FIT_INPUT_MODEL), as the same
                // refusal from `ferx_simulate_with_uncertainty()` is.
                Err(e) => return Err(engine_refusal("Fit error: ", e)),
            }
        }
    };
    let omega = OmegaMatrix::from_matrix(
        omega_mat,
        template.omega.eta_names.clone(),
        template.omega.diagonal,
    );

    Ok(ModelParameters {
        theta: theta.to_vec(),
        theta_names: template.theta_names.clone(),
        theta_lower: template.theta_lower.clone(),
        theta_upper: template.theta_upper.clone(),
        theta_fixed: template.theta_fixed.clone(),
        omega,
        omega_fixed: template.omega_fixed.clone(),
        sigma: SigmaVector {
            values: sigma.to_vec(),
            names: template.sigma.names.clone(),
        },
        sigma_fixed: template.sigma_fixed.clone(),
        omega_iov,
        kappa_fixed: template.kappa_fixed.clone(),
        mixture,
        residual_correlations,
        residual_correlation_fixed: template.residual_correlation_fixed.clone(),
    })
}

// -- Helper: build a minimal FitResult from R-supplied arrays so the
//    uncertainty path can be exercised without re-running fit() from R.
//    Only the fields that simulate_with_uncertainty / fitted_params_from_result
//    actually read are populated with real values; the rest get sensible
//    defaults that won't be inspected. --
#[allow(clippy::too_many_arguments)]
fn build_fit_result_for_uncertainty(
    model: &CompiledModel,
    theta: &[f64],
    omega_flat: &[f64],
    omega_dim: i32,
    sigma: &[f64],
    omega_iov_flat: &[f64],
    omega_iov_dim: i32,
    unc: &FitUncertainty,
    residual_rho: &[f64],
    residual_rho_pairs: &[i32],
    mixture_overrides: &[f64],
    packed_estimate: &[f64],
    fit_bindings: &List,
) -> std::result::Result<FitResult, String> {
    let FitUncertainty {
        method,
        cov_matrix_flat,
        cov_matrix_dim,
        sir_resamples_flat,
        sir_resamples_n,
        sir_resamples_dim,
    } = *unc;
    let template = &model.default_params;
    if theta.len() != template.theta.len() {
        return Err(format!(
            "Uncertainty error: theta length {} does not match model ({} expected)",
            theta.len(),
            template.theta.len()
        ));
    }
    if sigma.len() != template.sigma.values.len() {
        return Err(format!(
            "Uncertainty error: sigma length {} does not match model ({} expected)",
            sigma.len(),
            template.sigma.values.len()
        ));
    }
    let d = omega_dim as usize;
    if d != template.omega.dim() {
        return Err(format!(
            "Uncertainty error: omega dim {} does not match model ({} expected)",
            d,
            template.omega.dim()
        ));
    }
    if omega_flat.len() != d * d {
        return Err(format!(
            "Uncertainty error: omega_flat length {} does not match dim²={}",
            omega_flat.len(),
            d * d
        ));
    }
    let omega_mat = DMatrix::from_row_slice(d, d, omega_flat);

    let (covariance_matrix, sir_resamples_packed) = match method {
        ferx_core::UncertaintyMethod::Asymptotic => {
            let cd = cov_matrix_dim as usize;
            if cd == 0 || cov_matrix_flat.is_empty() {
                return Err("Asymptotic uncertainty requires a covariance matrix on the \
                    fit object — re-fit with `covariance = TRUE`."
                    .to_string());
            }
            if cov_matrix_flat.len() != cd * cd {
                return Err(format!(
                    "Uncertainty error: cov_matrix_flat length {} does not match dim²={}",
                    cov_matrix_flat.len(),
                    cd * cd
                ));
            }
            let cov = DMatrix::from_row_slice(cd, cd, cov_matrix_flat);
            (Some(cov), None)
        }
        ferx_core::UncertaintyMethod::Sir => {
            let n = sir_resamples_n as usize;
            let pd = sir_resamples_dim as usize;
            if n == 0 || pd == 0 || sir_resamples_flat.is_empty() {
                return Err("SIR uncertainty requires resamples on the fit object — \
                    run `ferx_sir(fit, sir_keep_samples = TRUE)`, or fit with \
                    `ferx_fit(..., sir = TRUE, settings = list(sir_keep_samples = TRUE))`."
                    .to_string());
            }
            if sir_resamples_flat.len() != n * pd {
                return Err(format!(
                    "Uncertainty error: sir_resamples_flat length {} does not match \
                     n_resamples * packed_dim = {} * {} = {}",
                    sir_resamples_flat.len(),
                    n,
                    pd,
                    n * pd
                ));
            }
            let mut pool: Vec<Vec<f64>> = Vec::with_capacity(n);
            for i in 0..n {
                pool.push(sir_resamples_flat[i * pd..(i + 1) * pd].to_vec());
            }
            (None, Some(pool))
        }
    };

    let mut fit_result = default_fit_result(
        model,
        theta.to_vec(),
        omega_mat,
        sigma.to_vec(),
        omega_iov_from_fit(model, omega_iov_flat, omega_iov_dim)?.map(|m| m.matrix),
        covariance_matrix,
        sir_resamples_packed,
        residual_correlations_from_fit(model, residual_rho, residual_rho_pairs)
            .map_err(|e| format!("Uncertainty error: {e}"))?,
        (!mixture_overrides.is_empty()).then(|| mixture_overrides.to_vec()),
        (!packed_estimate.is_empty()).then(|| packed_estimate.to_vec()),
    );
    // What the fit's covariance step held (#737 review, finding 3): the
    // asymptotic draws keep a profiled level on its bound (ferx-core #2418)
    // and a guard collapse on its rail (#2797) from these two lists. A zero
    // row in the matrix is not enough, since the regularised Cholesky adds
    // 1e-8 to it, and the coordinate would scatter about 1e-4 around its value.
    fit_result.profiled_levels_at_bound =
        profiled_levels_at_bound_from_r(fit_bindings, &template.theta_names)?;
    fit_result.held_at_bound = held_at_bound_from_r(fit_bindings, template)?;
    Ok(fit_result)
}

/// The uncertainty payload of a fit as R flattens it
/// (`validate_fit_for_uncertainty()`): the method, and the covariance matrix or
/// the SIR resample pool it draws from (the other one empty). Shared by
/// `ferx_rust_simulate_with_uncertainty` and the adaptive from-fit path
/// (ferx-core #946), so both rebuild the fit's `FitResult` the same way.
#[derive(Clone, Copy)]
struct FitUncertainty<'a> {
    method: ferx_core::UncertaintyMethod,
    cov_matrix_flat: &'a [f64],
    cov_matrix_dim: i32,
    sir_resamples_flat: &'a [f64],
    sir_resamples_n: i32,
    sir_resamples_dim: i32,
}

/// The R spelling of an uncertainty method, decoded to the engine enum.
fn uncertainty_method_from_r(method: &str) -> std::result::Result<ferx_core::UncertaintyMethod, String> {
    match method.trim().to_lowercase().as_str() {
        "asymptotic" | "cov" | "covariance" => Ok(ferx_core::UncertaintyMethod::Asymptotic),
        "sir" => Ok(ferx_core::UncertaintyMethod::Sir),
        other => Err(format!(
            "Unknown uncertainty method '{other}' — expected 'asymptotic' or 'sir'"
        )),
    }
}

/// `FitResult::saem_objective` (ferx-core #2973) as a named list, or NULL.
/// `kind` names the evaluator that produced `ofv`, spelled as its `saem_ofv`
/// value (`saem`, `imp`, `agq`): `imp` also after the engine's fallback or a
/// `[saem, imp]` eval-only chain. `is_likelihood` is `kind != saem`, the
/// engine's rule for whether AIC/BIC exist. The counts are doubles so a large
/// `saem_ofv_samples` cannot wrap in R's 32-bit integers.
fn saem_objective_to_r(o: Option<&ferx_core::SaemObjective>) -> Robj {
    let Some(o) = o else { return Robj::from(()) };
    let kind = match o.kind {
        ferx_core::SaemOfv::Saem => "saem",
        ferx_core::SaemOfv::Imp => "imp",
        ferx_core::SaemOfv::Agq => "agq",
        // Never stored (core documents `kind` is never Focei); spelled anyway.
        ferx_core::SaemOfv::Focei => "focei",
    };
    let na = || Robj::from(Rfloat::na());
    list!(
        kind = kind,
        is_likelihood = !matches!(o.kind, ferx_core::SaemOfv::Saem),
        mc_standard_error = o.mc_standard_error.map_or_else(na, Robj::from),
        n_samples = o.n_samples.map_or_else(na, |k| Robj::from(k as f64)),
        n_nodes = o.n_nodes.map_or_else(na, |k| Robj::from(k as f64)),
        foce_ofv = o.foce_ofv
    )
    .into()
}

// Build a defaulted FitResult populated with the fields that
// fitted_params_from_result / simulate_with_uncertainty actually read. Other
// fields get neutral defaults — none of them are inspected on this path.
#[allow(clippy::too_many_arguments)]
fn default_fit_result(
    model: &CompiledModel,
    theta: Vec<f64>,
    omega: DMatrix<f64>,
    sigma: Vec<f64>,
    omega_iov: Option<DMatrix<f64>>,
    covariance_matrix: Option<DMatrix<f64>>,
    sir_resamples_packed: Option<Vec<Vec<f64>>>,
    residual_correlations_resolved: Vec<ResidualCorrelation>,
    mixture_overrides: Option<Vec<f64>>,
    packed_estimate: Option<Vec<f64>>,
) -> FitResult {
    let template = &model.default_params;
    FitResult {
        // ferx-core main added a checkpoint-restore flag; a defaulted FitResult is
        // never a restored one.
        restored_from_checkpoint: false,
        // ferx-core #3540: the per-draw SIR record; no skeleton step reads it.
        sir_diagnostics: None,
        // ferx-core #2669 (#1716): density-ETA reporting; no skeleton step reads it.
        ofv_is_importance_sampling: false,
        typical_values: Vec::new(),
        eta_effect_quantile_ci: Vec::new(),
        kappa_distributions: Vec::new(),
        // ferx-core #2695: bundle slots no skeleton step reads.
        cov_fixed: Vec::new(),
        // ferx-core #1863: None reads as "unknown", which no skeleton step needs.
        sir_resamples_columns: None,
        interface_extras: None,
        trace_csv: None,
        // ferx-core #1082 PR4: per-level kappa output. Only the console, sdtab
        // and .fitrx writers read it; the uncertainty draws take each kappa's
        // level from the model.
        kappa_levels: Vec::new(),
        ebe_kappas_by_level: Vec::new(),
        // ferx-core #1767 / #1805 / #1776 / #1790: the settings a fit's SIR and
        // estimating stage ran under, how it read its data, a fingerprint of its
        // population and its IOV occasion rule. This scaffold carries R-supplied
        // estimates into the uncertainty draws, which read none of them.
        sir_settings: None,
        scoring_settings: None,
        reader_settings: None,
        population_fingerprint: None,
        iov_occasion: None,
        // ferx-core #1668: the level-block / covariate-statistic bindings the model was
        // compiled from, copied as ferx-core's own fit() does.
        data_bindings: model.data_bindings().clone(),
        // ferx-core #1444 / covariance-estimator label: a skeleton FitResult ran
        // neither SAEM nor a covariance step of its own.
        saem_mh_accept_tail: None,
        covariance_method: None,
        // ferx-core main grew `residual_correlations` and `vi` after the rev
        // this branch originally pinned. The *pairing* is a property of the
        // compiled model and is taken from there, but a plain `block_sigma`
        // estimates rho, so the fitted value is overlaid on top - reading the
        // model's own value would reconstruct this fit at its declared initial
        // correlation. This scaffold carries no VI run. The two weighted-kappa
        // fields it also grew (#1031) are set below, beside `kappa_init_as_sd`.
        residual_correlations: residual_correlations_resolved,
        // Parallel FIX flags and standard errors for those correlations
        // (ferx-core #847): the declaration is structural and comes from the
        // template; the SEs would come from a covariance step this scaffold
        // never runs.
        residual_correlation_fixed: template.residual_correlation_fixed.clone(),
        se_residual_correlations: None,
        // The packed Omega / kappa layout (ferx-core #1177). `fit()` records it
        // as `Some(params.omega.diagonal)`; the covariance matrix handed in
        // here was packed with the model's own layout, so report that rather
        // than `None` - `natural_scale_covariance()` needs it to put a
        // `block_omega` covariance back on the natural scale.
        omega_is_diagonal: Some(template.omega.diagonal),
        kappa_is_diagonal: template.omega_iov.as_ref().map(|m| m.diagonal),
        vi: None,
        method: EstimationMethod::FoceI,
        method_chain: vec![EstimationMethod::FoceI],
        bayes: None,
        cond_dist: None,
        converged: true,
        ofv: 0.0,
        // ferx-core main split the objective into data and prior halves (#254).
        // This scaffold exists only to carry R-supplied estimates into the
        // uncertainty path, which reads no objective at all, so both halves stay
        // 0 beside the `ofv: 0.0` above and the per-parameter prior report is
        // empty - what an unpriored fit reports.
        ofv_data: 0.0,
        ofv_prior: 0.0,
        prior_summary: Vec::new(),
        // ferx-core #2973: information criteria are `None` unless the reported
        // objective is a likelihood; this scaffold reports none.
        aic: None,
        bic: None,
        saem_objective: None,
        theta,
        theta_names: model.theta_names.clone(),
        eta_names: template.omega.eta_names.clone(),
        omega,
        sigma,
        sigma_names: template.sigma.names.clone(),
        error_model: model.error_model,
        covariance_matrix,
        se_theta: None,
        se_omega: None,
        se_sigma: None,
        theta_fixed: template.theta_fixed.clone(),
        omega_fixed: template.omega_fixed.clone(),
        sigma_fixed: template.sigma_fixed.clone(),
        subjects: Vec::new(),
        n_obs: 0,
        n_subjects: 0,
        n_parameters: 0,
        n_iterations: 0,
        interaction: true,
        warnings: Vec::new(),
        sir_ci_theta: None,
        sir_ci_omega: None,
        sir_ci_sigma: None,
        sir_ci_kappa: None,
        sir_ess: None,
        sir_resamples_packed,
        importance_sampling: None,
        impmap_trace: None,
        // The IOV covariance the uncertainty draws are taken around. Dropping it once made
        // ferx-core's `fitted_params_from_result` fall back to the model file's *initial*
        // Omega_IOV, simulating the wrong inter-occasion spread with no diagnostic (#1019);
        // since ferx-core #1789 / #1833 it refuses a kappa model without one (E_PARAM_SHAPE).
        omega_iov,
        kappa_names: model.kappa_names.clone(),
        kappa_fixed: template.kappa_fixed.clone(),
        se_kappa: None,
        shrinkage_kappa: Vec::new(),
        shrinkage_kappa_by_occ: Vec::new(),
        ebe_kappas: Vec::new(),
        saem_mu_ref_m_step_evals_saved: None,
        saem_n_subjects_hmc: None,
        mstep_optimizer_used: None,
        gradient_method_inner: String::new(),
        gradient_method_outer: String::new(),
        uses_ode_solver: model.is_ode_based(),
        // ferx-core #2021: set only by a fit that ran the exact linear
        // (matrix exponential) path; this one was synthesized, not run.
        ode_linear_exact: false,
        // ferx-core #1065: the uncertainty draws do not read which blocks were
        // profiled; the fit's level values are already in `theta`.
        profiled_blocks: Vec::new(),
        // ferx-core #2112 / #2797: which coordinates the fit's step held. The
        // uncertainty draws read both lists, so `ferx_rust_simulate_with_uncertainty`
        // sets them from the fit's bindings; no other skeleton step reads them.
        profiled_levels_at_bound: Vec::new(),
        held_at_bound: Vec::new(),
        // ferx-core #2799 / #2785: no optimizer ran in this scaffold, so it
        // spent no budget, scored nothing by request, and has no stop or
        // Newton decrement to report.
        eval_budget_spent: false,
        evaluation_only: false,
        newton_decrement: None,
        optimizer_stop: None,
        n_threads_used: 1,
        nlopt_missing_algorithms: Vec::new(),
        covariance_n_evals_estimated: None,
        trace_path: None,
        // The optimizer's packed estimate (`fit$packed_estimate`; `None` when the
        // fit carries none). `fitted_params_from_result` reads it for one thing
        // only: a `[mixture]` fit's override values when it records no
        // `mixture_overrides` (a `.fitrx` saved before #655), and only when it
        // unpacks bit for bit to the theta / omega / sigma above (ferx-core
        // #1765 / #1815). Without it such a fit was refused on every from-fit
        // path while `ferx_sir()` / `ferx_covariance()` accepted it (ferx-r #675).
        packed_estimate,
        // A [mixture] fit's fitted per-class overrides (ferx-core #1765), the
        // one part of its parameters theta/omega/sigma do not rebuild; without
        // them `simulate_with_uncertainty` refuses such a fit.
        mixture_overrides,
        // ferx-core #2833: the overrides' descriptors and standard errors. No
        // skeleton step reads either: the uncertainty draws take each override
        // from the values above and the covariance matrix, and the rows R
        // prints come from a fit's own bytes, never from this scaffold.
        mixture_override_params: Vec::new(),
        se_mixture_overrides: None,
        // ferx-core #2867: what each start of a multi-start fit did. This
        // scaffold ran no start; the rows R shows come from a fit's own bytes.
        starts: Vec::new(),
        // No outer optimizer ran in this scaffold, so there is no init-escape
        // verdict, and no packed tally to classify: `model_selection::bic()`
        // reports NaN on the default `BicInputs` rather than a wrong penalty
        // (ferx-core #1177).
        left_init: None,
        bic_inputs: BicInputs::default(),
        ebe_convergence_warnings: 0,
        max_unconverged_subjects: 0,
        total_ebe_fallbacks: 0,
        total_ebe_nm_polished: 0,
        stationary_start: false,
        covariance_status: CovarianceStatus::Computed,
        shrinkage_eta: Vec::new(),
        shrinkage_eps: f64::NAN,
        wall_time_secs: 0.0,
        model_name: model.name.clone(),
        ferx_version: String::new(),
        eta_param_info: Vec::new(),
        kappa_param_types: Vec::new(),
        // `draw_asymptotic` reads this to draw a `logit_probability` theta on the
        // logit scale (ferx-core #1548). Left empty, the engine falls back to
        // log-normal draws that leave (0, 1) - the bug in ferx-r #373.
        theta_transform: model.theta_transform.clone(),
        theta_lower: template.theta_lower.clone(),
        sigma_types: Vec::new(),
        // ferx-core #3236: no print path reads this scaffold, and the engine's
        // per-sigma rule is pub(crate); empty reads as natural scale, as the
        // empty `sigma_types` beside it reads as unknown.
        sigma_log_scale: Vec::new(),
        // ferx-core #3251 / #3424: read only by the console, the .fitrx writer and
        // simulate_at_etas_diag, none of which this scaffold reaches.
        sigma_magnitude: Vec::new(),
        ebe_kappa_occasions: Vec::new(),
        cov_eigenvalues: None,
        cov_condition_number: None,
        eta_log_transformed: Vec::new(),
        omega_param_corr: None,
        omega_iov_param_corr: None,
        model_path: None,
        data_path: None,
        model_hash: None,
        data_hash: None,
        dw_statistic: f64::NAN,
        iwres_lag1_r: f64::NAN,
        uses_sde: false,
        omega_init_as_sd: Vec::new(),
        sigma_init_as_sd: Vec::new(),
        kappa_init_as_sd: Vec::new(),
        // ferx-core #1031 added the sample-size weight (`kappa K ~ g2 weight = N`)
        // to `FitResult` for reporting only; these skeleton results are never
        // printed, so both stay empty.
        kappa_weights: Vec::new(),
        kappa_weight_typical: Vec::new(),
        warnings_structured: Vec::new(),
        model_text: None,
        theta_init: Vec::new(),
        omega_init: nalgebra::DMatrix::zeros(0, 0),
        sigma_init: Vec::new(),
        obs_time_range: None,
        final_gradient: None,
        final_gradient_source: None,
        optimizer: "auto".to_string(),
        n_starts: 1,
        multi_start_seed: None,
        saem_seed: None,
        sir_seed: None,
        imp_seed: None,
        npde_seed: None,
        npde_match: None,
        bloq_method: "drop".to_string(),
        outer_maxiter: 0,
        outer_gtol: 0.0,
        inits_from_nca: None,
        covariate_names: Vec::new(),
        input_columns: Vec::new(),
        covariate_table: None,
        // ferx-core #1111 added the [covariate_model] relation echo; this
        // scaffold ran no fit, so it echoes no relations.
        covariate_relations: Vec::new(),
        exclusions: None,
        method_wall_times_secs: Vec::new(),
        covariance_wall_time_secs: 0.0,
        ofv_settlement_wall_time_secs: 0.0,
        subject_results_wall_time_secs: 0.0,
        environment: ferx_core::environment::EnvironmentInfo::default(),
        #[cfg(feature = "nn")]
        neural_networks: Vec::new(),
    }
}

/// Write a fit's final estimates into its model text as the initial values
/// (ferx-r #678): ferx-core's `ModelEdit::SeedInits`, the edit every search
/// writes its `final.ferx` with, then `ModelText::render`. Bounds, `FIX`
/// (left as declared), `(sd)` scale, block structure and every other block
/// are kept as written.
///
/// Two things `SeedInits` does not do are done here, around it:
///
/// * a free `block_sigma` takes the fitted residual covariance
///   (`seed_block_sigmas`): `SeedInits` leaves it at its declared values,
///   so a refit from the file started the residual model off the optimum;
/// * a `[mixture]` fit's per-class `omega(k)` / `sigma(k)` overrides take
///   their fitted values (`seed_mixture_overrides`), which `SeedInits` does
///   not read;
/// * a comment on a continuation line of a declaration `SeedInits` rewrote
///   is put back (`restore_trailing_comments`): the engine rewrites the
///   declaration onto its first line, keeping only that line's comment.
///
/// `SeedInits` reads only the estimates and their names, so the `FitResult`
/// is the uncertainty path's skeleton with the fit's own names laid over the
/// model's: a level-block model's theta names are data-derived and exist only
/// in the fit.
///
/// @param model_text The fitted model's source.
/// @param theta,theta_names Fitted theta, by name.
/// @param omega_flat,omega_dim,eta_names Fitted omega, row-major, by eta name.
/// @param sigma,sigma_names Fitted sigma on the SD scale, by name.
/// @param omega_iov_flat,omega_iov_dim,kappa_names Fitted kappa covariance
///   (`omega_iov_dim = 0` for none), by kappa name.
/// @param residual_rho,residual_rho_pairs Fitted `block_sigma` correlations
///   and their 1-based sigma pairs, flattened `i1, j1, i2, j2, ...`.
/// @param mixture_overrides A `[mixture]` fit's fitted per-class overrides
///   (`fit$mixture_overrides`; empty for none).
/// @param packed_estimate `fit$packed_estimate` (empty for none): the
///   overrides' source when `mixture_overrides` is empty (ferx-r #803 review).
/// @param fit_bindings The fit's data-derived bindings
///   (`.ferx_fit_binding_args()`): a `[covariate_model]` relation with a
///   symbolic centre declares its coefficients only once bound (ferx-r #821).
/// @return A list: `text`, the rendered model, and `notes`, one line per
///   declaration left as written that a refit would want seeded.
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_update_model(
    model_text: &str,
    theta: Vec<f64>,
    theta_names: Vec<String>,
    omega_flat: Vec<f64>,
    omega_dim: i32,
    eta_names: Vec<String>,
    sigma: Vec<f64>,
    sigma_names: Vec<String>,
    omega_iov_flat: Vec<f64>,
    omega_iov_dim: i32,
    kappa_names: Vec<String>,
    residual_rho: Vec<f64>,
    residual_rho_pairs: Vec<i32>,
    mixture_overrides: Vec<f64>,
    packed_estimate: Vec<f64>,
    fit_bindings: List,
) -> Robj {
    entry(move || {
        let parsed = ferx_core::parser::model_parser::parse_full_model(model_text)
            .map_err(|e| format!("Error parsing model: {e}"))?;
        let same_len = |what: &str, values: usize, names: usize| {
            if values == names {
                Ok(())
            } else {
                Err(format!(
                    "ferx_update_model: the fit carries {values} {what} estimates but {names} names"
                ))
            }
        };
        let d = omega_dim.max(0) as usize;
        if omega_flat.len() != d * d {
            return Err(format!(
                "ferx_update_model: omega_flat length {} does not match {d} x {d}",
                omega_flat.len()
            ));
        }
        let k = omega_iov_dim.max(0) as usize;
        if omega_iov_flat.len() != k * k {
            return Err(format!(
                "ferx_update_model: omega_iov_flat length {} does not match {k} x {k}",
                omega_iov_flat.len()
            ));
        }
        if residual_rho_pairs.len() != 2 * residual_rho.len() {
            return Err(format!(
                "ferx_update_model: {} residual correlations but {} pair indices",
                residual_rho.len(),
                residual_rho_pairs.len()
            ));
        }
        same_len("theta", theta.len(), theta_names.len())?;
        same_len("omega", d, eta_names.len())?;
        same_len("sigma", sigma.len(), sigma_names.len())?;
        same_len("kappa", k, kappa_names.len())?;

        let mut notes = Vec::new();
        let seeded = seed_block_sigmas(
            model_text,
            &sigma,
            &sigma_names,
            &residual_rho,
            &residual_rho_pairs,
            &mut notes,
        );
        level_block_notes(model_text, &theta_names, &mut notes);
        let seeded = if parsed.model.default_params.mixture.is_some() {
            let overrides = if mixture_overrides.is_empty() {
                mixture_overrides_from_packed(
                    &parsed.model,
                    &theta,
                    DMatrix::from_row_slice(d, d, &omega_flat),
                    &sigma,
                    (k > 0).then(|| DMatrix::from_row_slice(k, k, &omega_iov_flat)),
                    residual_correlations_from_fit(&parsed.model, &residual_rho, &residual_rho_pairs)
                        .unwrap_or_default(),
                    &packed_estimate,
                )
            } else {
                mixture_overrides
            };
            seed_mixture_overrides(&seeded, &overrides, &mut notes)
        } else {
            seeded
        };
        let mut text = ferx_core::edit::ModelText::parse(&seeded)?;
        let mut fit = default_fit_result(
            &parsed.model,
            theta,
            DMatrix::from_row_slice(d, d, &omega_flat),
            sigma,
            (k > 0).then(|| DMatrix::from_row_slice(k, k, &omega_iov_flat)),
            None,
            None,
            Vec::new(),
            None,
            None,
        );
        fit.covariate_relations = covariate_relations_from_fit(
            parsed,
            model_text,
            &fit_bindings_from_r(&fit_bindings)?,
            &fit.theta,
            &theta_names,
            &mut notes,
        );
        fit.theta_names = theta_names;
        fit.eta_names = eta_names;
        fit.sigma_names = sigma_names;
        fit.kappa_names = kappa_names;
        text.apply(ferx_core::edit::ModelEdit::SeedInits(&fit))?;
        let rendered = restore_trailing_comments(&seeded, &text.render());
        Ok(list!(text = rendered, notes = notes).into())
    })
}

/// The fit's `[covariate_model]` coefficients, for `SeedInits` to write into
/// each relation's `=>` clause (ferx-r #821): core fills
/// `FitResult::covariate_relations` at fit time but does not keep them in the
/// `.fitrx` bundle, so a skeleton without them left every coefficient at its
/// form's default. Built as core's `covariate_relation_estimates` builds them,
/// from the model's relations and the fit's theta by name. A relation with a
/// symbolic centre declares its theta only once bound, so the model is first
/// laid out on the fit's own statistics (`bind_layout_from_fit`). A fit
/// without them (a bundle saved before they were recorded, or one whose level
/// layout could not be made) keeps every coefficient as written, with a note,
/// as before #821: the rest of the model is still updated (#847 review, 1).
fn covariate_relations_from_fit(
    mut parsed: ParsedModel,
    model_text: &str,
    fitted: &DataBindings,
    theta: &[f64],
    theta_names: &[String],
    notes: &mut Vec<String>,
) -> Vec<CovariateRelationEstimate> {
    if needs_covariate_stats(&parsed) {
        if let Err(e) = bind_layout_from_fit(&mut parsed, model_text, fitted) {
            let reason = match e {
                BindError::Engine(e) => e.to_string(),
                BindError::Glue(s) => s,
            };
            notes.push(format!(
                "[covariate_model] coefficients left as written: {reason}"
            ));
            return Vec::new();
        }
    }
    let Some(spec) = parsed.model.covariate_model.as_ref() else {
        return Vec::new();
    };
    let estimate = |name: &str| {
        theta_names.iter().position(|n| n == name).and_then(|i| theta.get(i).copied())
    };
    spec.relations
        .iter()
        .map(|rel| CovariateRelationEstimate {
            parameter: rel.parameter.clone(),
            covariate: rel.covariate.clone(),
            form: rel.form.label().to_string(),
            center_source: rel.center.map(|c| c.label()),
            center: rel.resolved_center,
            expression: None,
            thetas: rel
                .thetas
                .iter()
                .map(|t| CovariateThetaEstimate {
                    name: t.name.clone(),
                    // A coefficient the fit does not name is left as written.
                    estimate: estimate(&t.name).unwrap_or(f64::NAN),
                    se: None,
                    fixed: t.fixed,
                    level: t.level,
                })
                .collect(),
        })
        .collect()
}

/// A model line split as ferx-core's editor splits it (`edit::code_of`, which
/// is crate-private): `(code_end, comment_start)` byte offsets into `line`,
/// the comment starting at the first `#` or `//` outside quotes. `None` for a
/// line with no comment.
fn split_comment(line: &str) -> Option<(usize, usize)> {
    let bytes = line.as_bytes();
    let mut quote: Option<u8> = None;
    for (i, &b) in bytes.iter().enumerate() {
        match quote {
            Some(q) => {
                if b == q {
                    quote = None;
                }
            }
            None if b == b'"' || b == b'\'' => quote = Some(b),
            None if b == b'#' || (b == b'/' && bytes.get(i + 1) == Some(&b'/')) => {
                return Some((line[..i].trim_end().len(), i));
            }
            None => {}
        }
    }
    None
}

/// A line and its terminator (`\r\n`, `\n` or none).
fn split_terminator(line: &str) -> (&str, &str) {
    let body = line.trim_end_matches(['\n', '\r']);
    (body, &line[body.len()..])
}

/// Write a fit's residual covariance into every free `block_sigma`
/// declaration of `[parameters]`: the lower triangle, row by row, of
/// `rho_ij * sd_i * sd_j` (`sd_i^2` on the diagonal) - the scale the parser
/// reads it on, variances and covariances. Only the numbers between the
/// brackets change, each in place, so a bracket written over several lines
/// keeps its lines, their layout and their comments. A `FIX` block - `FIX` on
/// the declaration, or on a line the parser folds onto it (`folded_fix`) - is
/// a statement about the model and is left alone, as `SeedInits` leaves a
/// `FIX` `block_omega`. A free block that cannot be seeded (the fit carries no
/// value for one of its sigmas or correlations, or its text is not the shape
/// the parser reads) is left as written with a note, so the caller can say the
/// file is not the fit's optimum.
fn seed_block_sigmas(
    model_text: &str,
    sigma: &[f64],
    sigma_names: &[String],
    rho: &[f64],
    rho_pairs: &[i32],
    notes: &mut Vec<String>,
) -> String {
    let sd: HashMap<&str, (usize, f64)> = sigma_names
        .iter()
        .zip(sigma.iter())
        .enumerate()
        .map(|(i, (n, v))| (n.as_str(), (i, *v)))
        .collect();
    let rho_of: HashMap<(usize, usize), f64> = rho_pairs
        .chunks(2)
        .zip(rho.iter())
        .filter(|(p, _)| p[0] >= 1 && p[1] >= 1)
        .map(|(p, r)| {
            let (a, b) = (p[0] as usize - 1, p[1] as usize - 1);
            ((a.min(b), a.max(b)), *r)
        })
        .collect();
    let is_fix = |code: &str| {
        code.split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
            .any(|w| w.eq_ignore_ascii_case("FIX"))
    };
    // A line's code: its body up to the comment, as (body, code_end).
    let code_of = |line: &str| -> (usize, usize) {
        let (body, _) = split_terminator(line);
        (body.len(), split_comment(body).map_or(body.trim_end().len(), |(end, _)| end))
    };

    let mut lines: Vec<String> = model_text.split_inclusive('\n').map(String::from).collect();
    let mut in_parameters = false;
    let mut at = 0;
    while at < lines.len() {
        let (_, code_len) = code_of(&lines[at]);
        let code = lines[at][..code_len].trim().to_string();
        at += 1;
        if code.starts_with('[') && code.ends_with(']') {
            in_parameters = code[1..code.len() - 1].trim().eq_ignore_ascii_case("parameters");
            continue;
        }
        let lower = code.to_ascii_lowercase();
        if !(in_parameters
            && lower.starts_with("block_sigma")
            && lower["block_sigma".len()..].trim_start().starts_with('('))
        {
            continue;
        }
        let first = at - 1;
        let label = code
            .find('(')
            .and_then(|o| code[o..].find(')').map(|c| code[o + 1..o + c].trim().to_string()))
            .unwrap_or_default();
        let mut leave = |why: String| {
            notes.push(format!(
                "block_sigma ({label}) {why}; its initial values were left as written, so a \
                 refit does not start at the fit's optimum"
            ))
        };

        // The bracket's extent: from the `[` after the names to the first `]`,
        // on as many lines as it takes, as (line, start, end) code ranges.
        let mut ranges: Vec<(usize, usize, usize)> = Vec::new();
        let mut decl_code = String::new();
        let mut last = first;
        let mut closed = false;
        let open = {
            let line = &lines[first];
            let (_, end) = code_of(line);
            line[..end]
                .find(')')
                .and_then(|c| line[c..end].find('[').map(|o| c + o + 1))
        };
        let Some(open) = open else {
            leave("does not open its bracket on the declaration line".to_string());
            continue;
        };
        let mut start = open;
        for (k, line) in lines.iter().enumerate().skip(first) {
            let (_, end) = code_of(line);
            decl_code.push_str(&line[..end]);
            decl_code.push(' ');
            last = k;
            if k > first && line[..end].trim().starts_with('[') {
                break;
            }
            match line[start.min(end)..end].find(']') {
                Some(c) => {
                    ranges.push((k, start, start + c));
                    closed = true;
                    break;
                }
                None => ranges.push((k, start.min(end), end)),
            }
            start = 0;
        }
        if !closed {
            leave("does not close its bracket".to_string());
            continue;
        }
        at = last + 1;
        let tail_fix = {
            let refs: Vec<&str> = lines[at..].iter().map(String::as_str).collect();
            folded_fix(&refs)
        };
        if is_fix(&decl_code) || tail_fix {
            continue;
        }

        let names: Vec<&str> = label.split(',').map(str::trim).collect();
        let mut missing: Vec<String> = Vec::new();
        let idx: Vec<(usize, f64)> = names
            .iter()
            .filter_map(|n| {
                let got = sd.get(n).copied().filter(|(_, v)| v.is_finite());
                if got.is_none() {
                    missing.push(format!("sigma {n}"));
                }
                got
            })
            .collect();
        let mut values = Vec::new();
        if missing.is_empty() {
            for (r, &(ir, sr)) in idx.iter().enumerate() {
                for (c, &(ic, sc)) in idx.iter().enumerate().take(r + 1) {
                    if r == c {
                        values.push(sr * sr);
                        continue;
                    }
                    match rho_of.get(&(ir.min(ic), ir.max(ic))).filter(|v| v.is_finite()) {
                        Some(rho) => values.push(rho * sr * sc),
                        None => missing.push(format!("the {} ~ {} correlation", names[r], names[c])),
                    }
                }
            }
        }
        if !missing.is_empty() {
            leave(format!("has no fitted value in the fit for {}", missing.join(", ")));
            continue;
        }

        // The numbers in the bracket, in order: each maximal run of number
        // characters between separators.
        let is_num = |c: char| c.is_ascii_digit() || matches!(c, '.' | 'e' | 'E' | '+' | '-');
        let mut tokens: Vec<(usize, usize, usize)> = Vec::new();
        for &(k, s, e) in &ranges {
            let seg = &lines[k][s..e];
            let mut i = 0;
            while i < seg.len() {
                let c = seg[i..].chars().next().expect("in bounds");
                if is_num(c) {
                    let len = seg[i..].find(|c: char| !is_num(c)).unwrap_or(seg.len() - i);
                    tokens.push((k, s + i, s + i + len));
                    i += len;
                } else {
                    i += c.len_utf8();
                }
            }
        }
        if tokens.len() != values.len() {
            leave(format!(
                "holds {} numbers where its {} sigmas take {}",
                tokens.len(),
                names.len(),
                values.len()
            ));
            continue;
        }
        // Right to left within a line, so earlier offsets stay valid.
        for (&(k, s, e), v) in tokens.iter().zip(values.iter()).rev() {
            lines[k].replace_range(s..e, &format!("{v}"));
        }
    }
    lines.concat()
}

/// The comment after a line's code, with the whitespace before it: `None` for
/// a line without one, or one that is only a comment.
fn trailing_comment(line: &str) -> Option<(&str, &str)> {
    let (body, _) = split_terminator(line);
    let (end, start) = split_comment(body)?;
    (!body[..end].trim().is_empty()).then(|| (&body[end..start], &body[start..]))
}

/// What a declaration line names before its value - `theta TVCL`,
/// `omega ETA_V`, `block_omega` - which a rewrite keeps; a continuation line
/// (`0.02, 0.02]`) has none. Comment-stripped and trimmed.
fn declaration_head(line: &str) -> &str {
    let (body, _) = split_terminator(line);
    let code = split_comment(body).map_or(body, |(end, _)| &body[..end]).trim();
    match code.find(['(', '~', '=', '[']) {
        Some(at) => code[..at].trim_end(),
        None => "",
    }
}

/// A note for every free `theta NAME[...]` level block, which no edit can
/// seed: the DSL gives a block one `(init, lower, upper)` for all its levels
/// (and a constrained `contrast` block must start at 0), so the fitted level
/// values have nowhere to go and `SeedInits` leaves the declaration as
/// written. The file is then not the fit's optimum, and the caller says so
/// rather than hand back a model that looks final.
fn level_block_notes(model_text: &str, theta_names: &[String], notes: &mut Vec<String>) {
    let mut in_parameters = false;
    for line in model_text.split_inclusive('\n') {
        let (body, _) = split_terminator(line);
        let code = split_comment(body).map_or(body, |(end, _)| &body[..end]).trim();
        if code.starts_with('[') && code.ends_with(']') {
            in_parameters = code[1..code.len() - 1].trim().eq_ignore_ascii_case("parameters");
            continue;
        }
        let Some(rest) = code.strip_prefix("theta").filter(|_| in_parameters) else {
            continue;
        };
        let rest = rest.trim_start();
        let name_len = rest
            .find(|c: char| !(c.is_ascii_alphanumeric() || c == '_'))
            .unwrap_or(rest.len());
        if name_len == 0 || !rest[name_len..].starts_with('[') {
            continue;
        }
        let words = code.split(|c: char| !c.is_ascii_alphanumeric() && c != '_');
        if words.clone().any(|w| w.eq_ignore_ascii_case("FIX")) {
            continue;
        }
        let name = &rest[..name_len];
        let prefix = format!("{name}[");
        let n = theta_names.iter().filter(|t| t.starts_with(&prefix)).count();
        notes.push(format!(
            "theta {name}[...] has {n} fitted level values, but a level block takes one initial \
             value for all its levels; it was left as written, so a refit does not start at the \
             fit's optimum"
        ));
    }
}

/// Whether the lines after a block declaration fold a `FIX` onto it: the
/// parser folds a line holding only `FIX` or a scale tag onto the block
/// declaration before it (`folds_onto_block_declaration`, crate-private), so
/// `block_sigma (A, B) = [...]` with `FIX` on the next line is a `FIX` block.
/// Blank and comment-only lines between them are skipped, as the parser
/// skips them.
fn folded_fix(after: &[&str]) -> bool {
    for line in after {
        let (body, _) = split_terminator(line);
        let code = split_comment(body).map_or(body, |(end, _)| &body[..end]).trim();
        if code.is_empty() {
            continue;
        }
        if code.eq_ignore_ascii_case("FIX") {
            return true;
        }
        let tag = code
            .strip_prefix('(')
            .and_then(|c| c.strip_suffix(')'))
            .map(|c| c.trim().to_ascii_lowercase());
        if !matches!(tag.as_deref(), Some("sd" | "variance" | "var")) {
            return false;
        }
    }
    false
}

/// A `[mixture]` fit's override values in `fit$mixture_overrides` order (each
/// `omega(k)` class variance, then each `sigma(k)` class sigma), read from its
/// packed estimate, for a fit that records no values (a `.fitrx` saved before
/// ferx-r #655; #803 review). The engine reads the vector only when it unpacks
/// bit for bit to the fit's estimates (ferx-core #1815), as on every from-fit
/// path (#675); otherwise this is empty and the overrides stay as written,
/// with `seed_mixture_overrides`' note.
#[allow(clippy::too_many_arguments)]
fn mixture_overrides_from_packed(
    model: &CompiledModel,
    theta: &[f64],
    omega: DMatrix<f64>,
    sigma: &[f64],
    omega_iov: Option<DMatrix<f64>>,
    residual_correlations: Vec<ResidualCorrelation>,
    packed_estimate: &[f64],
) -> Vec<f64> {
    if packed_estimate.is_empty() {
        return Vec::new();
    }
    let skeleton = default_fit_result(
        model,
        theta.to_vec(),
        omega,
        sigma.to_vec(),
        omega_iov,
        None,
        None,
        residual_correlations,
        None,
        Some(packed_estimate.to_vec()),
    );
    let Ok(params) =
        ferx_core::estimation::uncertainty_samples::fitted_params_from_result(&skeleton, model)
    else {
        return Vec::new();
    };
    let Some(mix) = params.mixture else {
        return Vec::new();
    };
    let omega = mix.omega_override_addr.iter().map(|&(c, e)| mix.omega[c].matrix[(e, e)]);
    let sigma = mix.sigma_override_addr.iter().map(|&(c, i)| mix.sigma[c].values[i]);
    omega.chain(sigma).collect()
}

/// Write a `[mixture]` fit's per-class overrides into their declarations
/// (ferx-r #678), which `SeedInits` does not read: `overrides` is
/// `FitResult::mixture_overrides`, each `omega(k)` override's class variance
/// and then each `sigma(k)` override's class SD, in declaration order. A value
/// is written on its line's own scale - the variance, or the SD under `(sd)`,
/// for either kind - and replaces only the number after `~`. A `FIX` override
/// is left as written, as a `FIX` base parameter is. A fit that records no
/// overrides, or another count than the block declares, leaves every override
/// as written, with a note.
fn seed_mixture_overrides(model_text: &str, overrides: &[f64], notes: &mut Vec<String>) -> String {
    // (line index, is_omega) of every override declaration, in file order.
    let lines: Vec<&str> = model_text.split_inclusive('\n').collect();
    let mut decls: Vec<(usize, bool)> = Vec::new();
    let mut in_mixture = false;
    for (at, line) in lines.iter().enumerate() {
        let (body, _) = split_terminator(line);
        let code = split_comment(body).map_or(body, |(end, _)| &body[..end]).trim();
        if code.starts_with('[') && code.ends_with(']') {
            in_mixture = code[1..code.len() - 1].trim().eq_ignore_ascii_case("mixture");
            continue;
        }
        let lower = code.to_ascii_lowercase();
        let kind = ["omega", "sigma"].into_iter().find(|k| {
            in_mixture && lower.starts_with(k) && lower[k.len()..].trim_start().starts_with('(')
        });
        if let Some(k) = kind {
            decls.push((at, k == "omega"));
        }
    }
    if decls.is_empty() {
        return model_text.to_string();
    }
    if overrides.len() != decls.len() {
        notes.push(format!(
            "the fit records {} [mixture] override values but the model declares {} \
             `omega(k)` / `sigma(k)` overrides; they were left as written",
            overrides.len(),
            decls.len()
        ));
        return model_text.to_string();
    }
    // The fit's layout: every omega override first, then every sigma one.
    let n_omega = decls.iter().filter(|(_, o)| *o).count();
    let (mut next_omega, mut next_sigma) = (0usize, n_omega);
    let mut value_at: HashMap<usize, (bool, f64)> = HashMap::new();
    for &(at, is_omega) in &decls {
        let slot = if is_omega { &mut next_omega } else { &mut next_sigma };
        value_at.insert(at, (is_omega, overrides[*slot]));
        *slot += 1;
    }

    let mut out = String::with_capacity(model_text.len());
    for (at, line) in lines.iter().enumerate() {
        let rewritten = value_at.get(&at).and_then(|&(is_omega, v)| {
            let (body, term) = split_terminator(line);
            let code_len = split_comment(body).map_or(body.trim_end().len(), |(end, _)| end);
            let code = &body[..code_len];
            let words = code.split(|c: char| !c.is_ascii_alphanumeric() && c != '_');
            if words.clone().any(|w| w.eq_ignore_ascii_case("FIX")) || !v.is_finite() {
                return None;
            }
            let as_sd = code.to_ascii_lowercase().replace(' ', "").contains("(sd)");
            let value = match (is_omega, as_sd) {
                (true, true) => v.sqrt(),
                (true, false) => v,
                (false, true) => v,
                (false, false) => v * v,
            };
            let tilde = code.find('~')?;
            let start = tilde + 1 + (code[tilde + 1..].len() - code[tilde + 1..].trim_start().len());
            let len = code[start..]
                .find(|c: char| !(c.is_ascii_digit() || matches!(c, '.' | 'e' | 'E' | '+' | '-')))
                .unwrap_or(code.len() - start);
            (len > 0).then(|| format!("{}{value}{}{term}", &body[..start], &body[start + len..]))
        });
        out.push_str(rewritten.as_deref().unwrap_or(line));
    }
    out
}

/// Put back the trailing comments `SeedInits` drops. It rewrites a
/// declaration's first line, keeping that line's own comment (ferx-core
/// #3229; before it, from the comment-stripped code), and deletes the
/// declaration's continuation lines, changing nothing else, so `rendered` is
/// `source` with some lines replaced in place and some removed after them.
/// Walking the two together, a source line that differs from the rendered one
/// is a rewritten declaration, the source lines after it that are missing from
/// `rendered` are its continuations (whole-line comments among them), and
/// every comment on them is appended to the rewritten line, with the first
/// one's spacing.
fn restore_trailing_comments(source: &str, rendered: &str) -> String {
    let src: Vec<&str> = source.split_inclusive('\n').collect();
    let out: Vec<&str> = rendered.split_inclusive('\n').collect();
    let mut result = String::with_capacity(rendered.len());
    let (mut i, mut j) = (0usize, 0usize);
    while j < out.len() {
        if i >= src.len() || src[i] == out[j] {
            result.push_str(out[j]);
            i += 1;
            j += 1;
            continue;
        }
        let mut comments: Vec<(&str, &str)> = trailing_comment(src[i]).into_iter().collect();
        let first_has_comment = !comments.is_empty();
        i += 1;
        // A continuation line is one `rendered` no longer has: neither the
        // next rendered line nor the declaration it was rewritten from.
        while i < src.len()
            && src.len() - i > out.len() - (j + 1)
            && out
                .get(j + 1)
                .is_none_or(|next| *next != src[i] && declaration_head(next) != declaration_head(src[i]))
        {
            let (body, _) = split_terminator(src[i]);
            if let Some((end, start)) = split_comment(body) {
                comments.push((&body[end..start], &body[start..]));
            }
            i += 1;
        }
        let (body, term) = split_terminator(out[j]);
        result.push_str(body);
        // Since ferx-core #3229 the rewritten line keeps its own comment, the
        // first line's: then only the continuation lines' are put back.
        let kept = usize::from(split_comment(body).is_some() && first_has_comment);
        for (n, (gap, comment)) in comments.iter().enumerate().skip(kept) {
            result.push_str(if n == 0 && !gap.is_empty() { gap } else { "  " });
            result.push_str(comment);
        }
        result.push_str(term);
        j += 1;
    }
    result
}

// -- Helper: SimulationResult slice → R data frame --

/// Attach simulation / data-reader diagnostics as a `simulation_warnings`
/// character-vector attribute on the returned data frame, so the caller can
/// surface them without changing the data-frame contract (an empty vector when
/// the run was clean). Mirrors how the fit path exposes `FitResult.warnings`,
/// but as an attribute since simulate and predict return a bare frame.
///
/// The engine's findings come from `diag`, a ferx-core `*_diag` result, never
/// `Population.warnings`: core folds the data reader's findings into that bundle
/// through its one suppression filter, and the raw list still holds the ones it
/// withholds (`W_NO_DOSES` / `W_CMT_DEFAULTED` on a compartment-free model,
/// `W_NO_DOSES` on the adaptive path; ferx-r #426, ferx-core #1645). Taking the
/// result rather than a `Vec<String>` makes relaying the raw list a compile
/// error (ferx-r #432). The one glue note in that bundle is
/// `note_nothing_simulated`'s, which is about the output. `glue_notes` holds the notes the glue itself writes,
/// which come first; its type, `OccasionNotes`, is built only by
/// `derive_file_occasions` and `derive_fit_occasions`, so it is closed too.
fn attach_sim_warnings(mut df: Robj, glue_notes: OccasionNotes, diag: &impl CoreDiag) -> Robj {
    let warnings = [glue_notes.as_slice(), diag.warnings()].concat();
    df.set_attrib("simulation_warnings", warnings).unwrap();
    df
}

/// A ferx-core result whose `warnings` is core's non-fit diagnostics bundle,
/// the only source `attach_sim_warnings` accepts for the engine's findings
/// (ferx-r #432). Implement it only for a core result built by
/// `postfit::non_fit_diagnostics` (or folded through the same filter) - never
/// for `Population` or a wrapper around its `warnings`.
trait CoreDiag {
    fn warnings(&self) -> &[String];
}

impl CoreDiag for ferx_core::SimulationOutput {
    fn warnings(&self) -> &[String] {
        &self.warnings
    }
}

impl CoreDiag for ferx_core::PredictionOutput {
    fn warnings(&self) -> &[String] {
        &self.warnings
    }
}

impl CoreDiag for ferx_core::TteVpc {
    fn warnings(&self) -> &[String] {
        &self.warnings
    }
}

/// `W_VPC_RTTE_ENDS_ON_EVENT`, then the simulator's bundle (ferx-core #1886 PR2).
impl CoreDiag for ferx_core::RtteVpc {
    fn warnings(&self) -> &[String] {
        &self.warnings
    }
}

/// `W_VPC_KMMC_TIME_VARYING_COVARIATE`, then the simulator's bundle (#1886 PR3).
impl CoreDiag for ferx_core::KmmcVpc {
    fn warnings(&self) -> &[String] {
        &self.warnings
    }
}

/// The simulator's bundle (ferx-core #1887).
impl CoreDiag for ferx_core::CifVpc {
    fn warnings(&self) -> &[String] {
        &self.warnings
    }
}

impl CoreDiag for ferx_core::SurvivalPredictionOutput {
    fn warnings(&self) -> &[String] {
        &self.warnings
    }
}

impl CoreDiag for ferx_core::AdaptiveSimulationResult {
    fn warnings(&self) -> &[String] {
        &self.warnings
    }
}

fn sim_results_to_df(results: &[ferx_core::api::SimulationResult]) -> Robj {
    let draw: Vec<i32> = results.iter().map(|r| r.draw as i32).collect();
    let sim: Vec<i32> = results.iter().map(|r| r.sim as i32).collect();
    let id: Vec<String> = results.iter().map(|r| r.id.clone()).collect();
    let time: Vec<f64> = results.iter().map(|r| r.time).collect();
    // CMT column value: the data-file CMT for Gaussian rows, the `[event_model] cmt`
    // for drug-driven TTE rows, the `[binary_model] cmt` for categorical rows -- so a
    // joint PK / event / binary simulation's rows stay distinguishable in one
    // long-format frame (without it, a binary draw was indistinguishable from a PK row
    // that failed to predict -- ferx-r #271).
    let cmt: Vec<i32> = results.iter().map(|r| r.cmt as i32).collect();
    // IPRED / DV_SIM / OBSERVED are emitted as `Option<f64>` so a value the
    // engine has no number for becomes R's `NA_real_` and not `NaN` (ferx-r
    // #283). The two are not interchangeable at the R prompt: `NA` prints as
    // the missing marker every other column uses and survives `format()` /
    // `write.csv()` as `NA`, while a bare `NaN` reads as an arithmetic failure
    // in the model -- which is exactly the wrong thing to conclude about a
    // continuous row's OBSERVED, where "no event flag here" is the normal case
    // for every non-TTE row in the frame. (`is.na()` was already TRUE for both,
    // so the documented `is.na(OBSERVED)` idiom is unchanged.)
    let na_if_nan = |v: f64| if v.is_nan() { None } else { Some(v) };
    let ipred: Vec<Option<f64>> = results.iter().map(|r| na_if_nan(r.ipred)).collect();
    // DV_SIM per outcome kind. The old code called `outcome.continuous_value()`
    // unconditionally, whose non-Gaussian arms return `f64::NAN` behind a
    // `debug_assert!(false)` misuse guard (compiled out in ferx-r's --release
    // build). So every binary draw came back as `NA` (ferx-r #271). Match on the
    // outcome instead: fold a categorical/count draw into DV_SIM as its numeric
    // outcome (0/1 for a `[binary_model]` endpoint), matching how the input CSV
    // codes DV and how NONMEM records it. TTE `Event` rows stay `NA` here -- their
    // payload is the sampled event time, already carried in the TIME column.
    let dv_sim: Vec<Option<f64>> = results
        .iter()
        .map(|r| match &r.outcome {
            SimOutcome::Continuous { value } => na_if_nan(*value),
            SimOutcome::Category { state } => Some(*state as f64),
            SimOutcome::Count { count } => Some(*count as f64),
            SimOutcome::Event { .. } => None,
        })
        .collect();
    // OBSERVED: a drug-driven TTE row (`SimOutcome::Event`) carries its event time in
    // TIME and the observed/censored flag here -- 1 = event fired before the horizon,
    // 0 = administratively right-censored at the horizon. It is NOT the input DV
    // (ferx-r #283): nothing in this frame echoes the data file's DV column, because
    // simulation *produces* that column. Gaussian rows are `NA`, so
    // `is.na(OBSERVED)` separates continuous rows from event rows (and the event
    // rows' DV_SIM / IPRED are `NA`, since there is no Gaussian prediction).
    let observed: Vec<Option<f64>> = results
        .iter()
        .map(|r| match r.outcome {
            ferx_core::SimOutcome::Event { observed, .. } => {
                Some(if observed { 1.0 } else { 0.0 })
            }
            _ => None,
        })
        .collect();

    // DRAW is leading because for legacy `simulate*` paths every row is
    // DRAW = 1 and downstream code can ignore the column; for
    // `simulate_with_uncertainty` it's the primary grouping variable for
    // computing uncertainty bands.
    let nrow = results.len();
    let mut cols: Vec<(&str, Robj)> = vec![
        ("DRAW", draw.into()),
        ("SIM", sim.into()),
        ("ID", subject_id_column(id)),
        ("TIME", time.into()),
        ("CMT", cmt.into()),
        ("IPRED", ipred.into()),
        ("DV_SIM", dv_sim.into()),
        ("OBSERVED", observed.into()),
    ];
    // MIXNUM: the 1-based `[mixture]` class core drew for this row's subject in
    // its (draw, sim) replicate (ferx-core #2372 / #2442) - NONMEM's `$TABLE
    // MIXNUM` under `$SIMULATION`, the column a VPC split by class groups on.
    // Core stamps it on every row of a mixture model and on none otherwise, so
    // the column is appended only when a row carries a class: a non-mixture
    // frame keeps its eight columns. Last, so positional readers of the frame
    // are undisturbed.
    if results.iter().any(|r| r.mixnum.is_some()) {
        let mixnum: Vec<Option<i32>> = results.iter().map(|r| r.mixnum.map(|k| k as i32)).collect();
        cols.push(("MIXNUM", mixnum.into()));
    }
    // ROW: the 1-based data-file row of the record a row simulates (ferx-core
    // #3591), the exact key back to the data. Appended only when a row has one, so a
    // `[simulation]` design or an in-memory population keeps its columns; a sampled
    // time-to-event row, which has no record, is NA.
    if results.iter().any(|r| r.row.is_some()) {
        let row: Vec<Option<i32>> = results.iter().map(|r| r.row.map(|k| k as i32)).collect();
        cols.push(("ROW", row.into()));
    }
    finish_df(cols, nrow)
}

/// Attach the per-subject drawn parameters of a simulation (ferx-core #2505) as a
/// `parameters` attribute on the observation frame: one row per `(DRAW, SIM, ID)`,
/// keyed on the frame's own columns so it joins back to the rows, never repeated
/// across them (a value is taken at the subject's first observation row, NONMEM's
/// `$TABLE ... FIRSTONLY`, and repeating it per row would hide that). R's
/// `ferx_sim_parameters()` is the accessor.
fn attach_sim_parameters(
    mut df: Robj,
    output: &ferx_core::SimulationOutput,
    model: &CompiledModel,
) -> Robj {
    df.set_attrib("parameters", sim_parameters_to_df(&output.parameters, model))
        .unwrap();
    df
}

/// [`ferx_core::SimulatedParameters`] as an R data frame (ferx-core #2505).
///
/// Columns: DRAW, SIM, ID (as `sim_results_to_df` spells them), MIXNUM on a
/// `[mixture]` model only (as in the observation frame), the eta names, then one
/// `<kappa>_<k>` column per kappa and occasion group `k` (1-based, in the order the
/// engine indexes a subject's occasions; NA past a subject's last occasion), the
/// `[individual_parameters]`, then the `[derived]` / `[output]` columns. `varying`
/// (the columns that change across some subject's observation rows) rides along as
/// a character attribute, and the frame is classed `ferx_sim_parameters` so its
/// print method can say so.
fn sim_parameters_to_df(table: &ferx_core::SimulatedParameters, model: &CompiledModel) -> Robj {
    let rows = &table.rows;
    let nrow = rows.len();
    let na_if_nan = |v: f64| if v.is_nan() { None } else { Some(v) };
    let mut names: Vec<String> = vec!["DRAW".into(), "SIM".into(), "ID".into()];
    let mut values: Vec<Robj> = vec![
        rows.iter().map(|r| r.draw as i32).collect::<Vec<i32>>().into(),
        rows.iter().map(|r| r.sim as i32).collect::<Vec<i32>>().into(),
        subject_id_column(rows.iter().map(|r| &r.id)),
    ];
    let has_mixnum = rows.iter().any(|r| r.mixnum.is_some());
    if has_mixnum {
        names.push("MIXNUM".into());
        values.push(
            rows.iter()
                .map(|r| r.mixnum.map(|k| k as i32))
                .collect::<Vec<Option<i32>>>()
                .into(),
        );
    }
    let mut push_block = |labels: &[String], pick: &dyn Fn(&ferx_core::SimulatedSubjectParameters, usize) -> Option<f64>| {
        for (j, label) in labels.iter().enumerate() {
            names.push(label.clone());
            values.push(
                rows.iter()
                    .map(|r| pick(r, j).and_then(na_if_nan))
                    .collect::<Vec<Option<f64>>>()
                    .into(),
            );
        }
    };
    push_block(&table.eta_names, &|r, j| r.eta.get(j).copied());
    let n_kappa = rows
        .iter()
        .flat_map(|r| r.kappas.iter().map(Vec::len))
        .max()
        .unwrap_or(0);
    let n_occ = rows.iter().map(|r| r.kappas.len()).max().unwrap_or(0);
    if n_kappa > 0 {
        for occ in 0..n_occ {
            let labels: Vec<String> = (0..n_kappa)
                .map(|k| {
                    let base = model
                        .kappa_names
                        .get(k)
                        .filter(|n| !n.is_empty())
                        .cloned()
                        .unwrap_or_else(|| format!("KAPPA{}", k + 1));
                    format!("{base}_{}", occ + 1)
                })
                .collect();
            push_block(&labels, &|r, k| r.kappas.get(occ).and_then(|v| v.get(k)).copied());
        }
    }
    push_block(&table.individual_names, &|r, j| r.individual.get(j).copied());
    push_block(&table.derived_names, &|r, j| r.derived.get(j).copied());
    let first_varying_candidate =
        names.len() - table.individual_names.len() - table.derived_names.len();
    // An eta, individual parameter or `[derived]` column spelled like a key
    // (`DRAW`, `SIM`, `ID`, `MIXNUM`) or a `<kappa>_<k>` column would otherwise
    // be a second column of that name, and `merge(sim, params, by = c("DRAW",
    // "SIM", "ID"))` would join on whichever R picks. The engine's own columns
    // claim their names first - the keys, MIXNUM, then the kappa columns, which
    // come after the etas in the frame - so the model's spelling is the one
    // renamed (#764 review, finding 1); the column order is unchanged.
    let n_key = if has_mixnum { 4 } else { 3 };
    let first_kappa = n_key + table.eta_names.len();
    let claim_order: Vec<usize> = (0..n_key)
        .chain(first_kappa..first_varying_candidate)
        .chain(n_key..first_kappa)
        .chain(first_varying_candidate..names.len())
        .collect();
    let unique = unique_column_names_in_order(&names, &claim_order);
    // `varying` names individual / `[derived]` columns: point it at their
    // column, renamed or not.
    let varying: Vec<String> = table
        .varying
        .iter()
        .map(|v| {
            (first_varying_candidate..names.len())
                .find(|&j| &names[j] == v)
                .map_or_else(|| v.clone(), |j| unique[j].clone())
        })
        .collect();
    let pairs: Vec<(&str, Robj)> = unique.iter().map(String::as_str).zip(values).collect();
    let mut df = finish_df(pairs, nrow);
    df.set_class(&["ferx_sim_parameters", "data.frame"]).unwrap();
    df.set_attrib("varying", varying).unwrap();
    df
}

// -- Helper: short label for the structural model. A model with no structural
//    model (ferx-core #3342), compartment-free and ODE models report their own
//    form regardless of the placeholder `pk_model` value the parser stores for
//    them, so those predicates are checked first.
//    The PK match is
//    exhaustive over `PkModel`, so this never needs to fall back to NULL on
//    the R side; the corresponding R doc still allows `NULL` because the
//    pre-fit regex parser in `.ferx_model_type()` can fail to recognise the
//    structural form. --
fn pk_model_type_label(model: &CompiledModel) -> String {
    if !model.has_structural_model() {
        return format!("none ({})", endpoint_labels(model).join(", "));
    }
    if model.is_algebraic() {
        return "compartment-free".to_string();
    }
    if model.is_ode_based() {
        return "ODE".to_string();
    }
    // ferx-core #176 collapsed the split `*_iv_bolus` / `*_infusion`
    // variants into a single `*_iv` per compartment count — the bolus
    // vs infusion route is now read per dose from the RATE column.
    // The model declaration alone no longer pins one or the other, so
    // the label drops the bolus/infusion suffix.
    match model.pk_model {
        PkModel::OneCptIv => "1-cpt IV",
        PkModel::OneCptOral => "1-cpt oral",
        PkModel::OneCptTransit => "1-cpt transit",
        PkModel::TwoCptIv => "2-cpt IV",
        PkModel::TwoCptOral => "2-cpt oral",
        PkModel::ThreeCptIv => "3-cpt IV",
        PkModel::ThreeCptOral => "3-cpt oral",
        PkModel::TwoCptTransit => "2-cpt transit",
        PkModel::OneCptIg => "1-cpt IG",
        PkModel::TwoCptIg => "2-cpt IG",
    }
    .to_string()
}

/// One label per distinct endpoint kind, in CMT order: the model block that
/// declares it and, where the block has several kinds, which one (#790). An
/// endpoint-only model is labelled by these instead of its placeholder `pk_model`.
fn endpoint_labels(model: &CompiledModel) -> Vec<&'static str> {
    let mut out: Vec<&'static str> = Vec::new();
    for e in model.endpoints.values() {
        let (_, label) = endpoint_kind(e);
        if !out.contains(&label) {
            out.push(label);
        }
    }
    out
}

/// One endpoint's kind (`gaussian`, `tte`, `rtte`, `binary`, `count`, `ctmm`,
/// `dtmm`: what `ferx_vpc()` routes on, #865) and its `model_type` label (the
/// declaring block and, where it has several kinds, which one, #790). The one
/// match over the endpoint variants, shared by `endpoint_labels()` and
/// `ferx_rust_model_endpoints()`.
fn endpoint_kind(e: &ferx_core::types::EndpointLikelihood) -> (&'static str, &'static str) {
    use ferx_core::types::{CountFamily, EndpointLikelihood as E, TteRecurrence};
    match e {
        E::Gaussian(_) => ("gaussian", "error_model"),
        E::Tte { recurrence: TteRecurrence::Repeated { .. }, .. } => ("rtte", "event_model rtte"),
        E::Tte { .. } => ("tte", "event_model tte"),
        E::Binary { .. } => ("binary", "binary_model"),
        E::Count { family: CountFamily::Poisson, .. } => ("count", "count_model poisson"),
        E::Count { family: CountFamily::NegBin, .. } => ("count", "count_model negbin"),
        E::Ctmm { .. } => ("ctmm", "markov_model ctmm"),
        E::Dtmm { .. } => ("dtmm", "markov_model dtmm"),
    }
}

/// The model's per-CMT endpoints, in CMT order, as `list(cmt, kind)` (kinds as
/// `endpoint_kind()` names them). Empty for a model whose observations are all
/// Gaussian on one implicit endpoint, as core's `endpoints` map is.
fn model_endpoint_kinds(model: &CompiledModel) -> (Vec<i32>, Vec<&'static str>) {
    model.endpoints.iter().map(|(c, e)| (*c as i32, endpoint_kind(e).0)).unzip()
}

/// One endpoint's residual-error label. Under log-transform-both-sides the error
/// is on the log scale and the label says so: `log(DV) ~ additive` /
/// `DV ~ log_additive` is `Additive`, and `log(DV) ~ combined` /
/// `DV ~ log_combined` is `LogCombined` (ferx-core #2729), which the engine
/// accepts only with `log_transform`.
fn error_model_to_string(em: ErrorModel, log_transform: bool) -> &'static str {
    match em {
        ErrorModel::Additive if log_transform => "additive (log-transformed)",
        ErrorModel::Additive => "additive",
        ErrorModel::Proportional => "proportional",
        ErrorModel::Combined => "combined",
        ErrorModel::LogCombined => "combined (log-transformed)",
    }
}

// Residual-error label for `model_structure`. Single-endpoint models report
// the bare error type ("proportional"); multi-endpoint (per-CMT) models report
// each compartment's error type, e.g. "per-CMT (CMT2=proportional,
// CMT3=additive)". Log-transform-both-sides (LTBS) models report
// "additive (log-transformed)" or "combined (log-transformed)" per endpoint,
// matching the R-side `.ferx_parse_structure`
// label so the fit object's `model_structure$residual` survives a `.fitrx`
// round-trip with the LTBS distinction intact.
fn residual_label(model: &CompiledModel) -> String {
    let base = residual_error_label(model);
    // Within-group residual correlation (ferx-core #1081): one `correlation`
    // line per model, appended so print's Residual line names it and its rho.
    match &model.residual_serial {
        Some(rs) => {
            let rho = model
                .theta_names
                .get(rs.rho_theta)
                .map(String::as_str)
                .unwrap_or("?");
            let by = if rs.by.len() == 1 {
                rs.by[0].clone()
            } else {
                format!("({})", rs.by.join(", "))
            };
            format!("{base}, correlation {}({rho}) by {by}", rs.kind.keyword())
        }
        None => base,
    }
}

fn residual_error_label(model: &CompiledModel) -> String {
    // LTBS applies to every endpoint; per-CMT LTBS is accepted since ferx-core
    // #2729 when every endpoint is on the log scale.
    let error_model_to_string = |em: ErrorModel| error_model_to_string(em, model.log_transform);
    match &model.error_spec {
        ErrorSpec::Single(em) => error_model_to_string(*em).to_string(),
        ErrorSpec::PerCmt(map) => {
            let mut cmts: Vec<usize> = map.keys().copied().collect();
            cmts.sort_unstable();
            let parts: Vec<String> = cmts
                .iter()
                .map(|c| format!("CMT{}={}", c, error_model_to_string(map[c].error_model)))
                .collect();
            format!("per-CMT ({})", parts.join(", "))
        }
        // Covariate-selected residual error (ferx-core #658): an `if/else` on a
        // covariate picks the endpoint per observation. Label each branch by its
        // source-order selector label ("branch0", ..., "else") and error model.
        ErrorSpec::Selected {
            selector,
            endpoints,
        } => {
            let mut keys: Vec<usize> = endpoints.keys().copied().collect();
            keys.sort_unstable();
            let parts: Vec<String> = keys
                .iter()
                .map(|k| {
                    let label = selector
                        .branch_labels
                        .get(*k)
                        .map(String::as_str)
                        .unwrap_or("?");
                    format!("{}={}", label, error_model_to_string(endpoints[k].error_model))
                })
                .collect();
            format!("covariate-selected ({})", parts.join(", "))
        }
    }
}

// -- Helper: build the model_structure sub-list from the parsed/compiled
//    model. Mirrors the shape that the R layer historically derived by
//    re-parsing the .ferx file (theta_names, model_type, iiv, iov, residual)
//    so it can be a drop-in canonical source for `ferx_model_inspect()`. --
fn model_structure_list(model: &CompiledModel) -> Robj {
    // Sample-size-weighted IOV (ferx-core #1031). Parallel to `iov`, with NA
    // for an unweighted kappa; empty when the model declares no weight at all,
    // which is what `.ferx_parse_structure()` produces for the pre-fit path.
    let iov_weights: Vec<Option<String>> = if model.has_weighted_kappa() {
        model
            .kappa_weights
            .iter()
            .map(|w| w.as_ref().map(|k| k.expr.clone()))
            .collect()
    } else {
        Vec::new()
    };
    let mut pairs: Vec<(&str, Robj)> = vec![
        ("theta_names", model.theta_names.clone().into()),
        ("model_type", pk_model_type_label(model).into()),
        ("iiv", model.eta_names.clone().into()),
        ("iov", model.kappa_names.clone().into()),
        ("iov_weights", iov_weights.into()),
    ];
    // An endpoint-only model has no residual error, so no `residual` field (#790).
    if model.has_structural_model() {
        pairs.push(("residual", residual_label(model).into()));
    }
    List::from_pairs(pairs).into()
}

// -- Helper: convert FitResult + Population to R named list --

/// The name ferx-core gives a model whose file declares no `model NAME` line.
///
/// Mirrors `ferx_core::parser::model_parser::UNNAMED_MODEL`, which is
/// `pub(crate)`: the engine's own fallback, `api::run::set_model_name`, swaps it
/// for the file stem, but that is `pub(crate)` too, and the glue's fit parses
/// the model itself. Once ferx-core exports either, use it here and drop this
/// copy (ferx-r #34).
const ENGINE_UNNAMED_MODEL: &str = "Unnamed";

/// The model name as R should see it: the declared name, or `""` when the file
/// declared none.
///
/// This is the one place the engine's placeholder crosses the FFI boundary, so
/// R's contract is plain - `""` means "no declared name, use the file stem" -
/// and no R code has to know the placeholder's spelling (ferx-r #34). A file
/// that declares `model Unnamed` reads as undeclared, as it does in ferx-core's
/// own `set_model_name`, so the R and CLI names agree.
fn declared_model_name(name: &str) -> &str {
    if name == ENGINE_UNNAMED_MODEL {
        ""
    } else {
        name
    }
}

/// Which coordinates of the packed covariance matrix the engine held (ferx-r
/// #424): FIX, and the structural zeros of a mixed block Omega. The engine's own
/// `packed_fixed_mask`, the mask its covariance step excludes, so a held row is
/// told from a degenerate one without reading it off a zero diagonal. Empty when
/// there is no matrix, or when the model's packed layout does not have the
/// matrix's dimension - R then has no mask rather than a misaligned one.
///
/// `theta_fixed` is the fit's own record, which adds to the model file's FIX
/// every theta the engine froze during the fit for having no effect on the
/// objective (ferx-r #613); its step held those too.
fn cov_matrix_held(model: &CompiledModel, theta_fixed: &[bool], cov_matrix_dim: i32) -> Vec<bool> {
    let mut params = model.default_params.clone();
    if theta_fixed.len() == params.theta_fixed.len() {
        for (f, &held) in params.theta_fixed.iter_mut().zip(theta_fixed) {
            *f |= held;
        }
    }
    let mask = ferx_core::estimation::parameterization::packed_fixed_mask(&params);
    if cov_matrix_dim > 0 && mask.len() == cov_matrix_dim as usize {
        mask
    } else {
        Vec::new()
    }
}

/// The FIX mask [`cov_matrix_held`] builds, plus every row the fit's own
/// covariance step held (`FitResult::cov_fixed`): since ferx-core #2797 a
/// coordinate collapsed onto the internal guard is held like a FIX one when `R`
/// is clean, with an all-zero row and column. Left out of the mask, that row
/// would read as an estimated parameter with a zero variance, and `cor_matrix`
/// would warn about it. A step mask of another length is ignored.
fn with_step_held(mut mask: Vec<bool>, step: &[bool]) -> Vec<bool> {
    if mask.len() == step.len() {
        for (m, &s) in mask.iter_mut().zip(step) {
            *m |= s;
        }
    }
    mask
}

/// Row / column labels of the packed covariance matrix (ferx-r #437), one per
/// coordinate in the engine's packing order - θ, Ω, σ, Ω_IOV, the `[mixture]`
/// Ω then Σ overrides, the `block_sigma` ρ's - so R no longer re-derives the
/// layout from counts (which read the κ segment as Ω and dropped every name on
/// an IOV model).
///
/// This is a second, hand-written walk of that order over the template
/// `cov_matrix_held` reads, not the engine's own: `packed_segments` is
/// `pub(crate)`, and the public `coordinate_names` spells entries differently
/// (`ETA_V~ETA_CL`, `ETA_CL_MIX2`). Only the total length is checked against
/// the matrix, so an engine reordering of two segments of equal length would
/// mislabel rows without an error; the end-to-end tests in
/// `test-ferx_covariance.R` pin the order for every pair the engine accepts.
///
/// Every variance is the bare declared name, block or diagonal alike; a block
/// covariance, in the column-major lower-triangle order `pack_params` uses, is
/// `ROW ~ COL` (`ETA_V ~ ETA_CL`), the one off-diagonal spelling of the
/// output-label convention, shared with the `block_sigma` ρ's (ferx-r #440).
/// Fallbacks per the output-label convention: `THETA<i>`, `OMEGA(i,j)`,
/// `SIGMA(i)`, `KAPPA<i>` (`KAPPA(i,j)` off the diagonal). A mixture override is
/// the overridden name with its class, `ETA_CL (class 2)`. Empty, like the mask,
/// when there is no matrix or the layout does not have its dimension.
fn cov_matrix_labels(model: &CompiledModel, cov_matrix_dim: i32) -> Vec<String> {
    let labels: Vec<String> = packed_parameter_entries(model, &model.default_params)
        .into_iter()
        .map(|(label, _)| label)
        .collect();
    if cov_matrix_dim > 0 && labels.len() == cov_matrix_dim as usize {
        labels
    } else {
        Vec::new()
    }
}

/// Every estimated quantity of the model in the packed order, labelled as
/// [`cov_matrix_labels`] documents, with its value in `params`: theta, the Omega
/// elements, sigma, the kappa elements, the `[mixture]` overrides, the
/// `block_sigma` correlations. Labels and layout come from the model's template,
/// values from `params` (NaN where `params` lacks one), so one function names
/// both `cov_matrix`'s rows and an adaptive run's drawn parameters (ferx-core
/// #946) and the two cannot drift apart.
fn packed_parameter_entries(model: &CompiledModel, params: &ModelParameters) -> Vec<(String, f64)> {
    let p = &model.default_params;
    let named = |names: &[String], k: usize| names.get(k).filter(|n| !n.is_empty()).cloned();
    let theta = |k: usize| named(&p.theta_names, k).unwrap_or_else(|| format!("THETA{}", k + 1));
    let eta = |k: usize| named(&p.omega.eta_names, k);
    let sigma = |k: usize| named(&p.sigma.names, k).unwrap_or_else(|| format!("SIGMA({})", k + 1));
    let at = |m: &DMatrix<f64>, r: usize, c: usize| {
        if r < m.nrows() && c < m.ncols() {
            m[(r, c)]
        } else {
            f64::NAN
        }
    };

    let mut entries: Vec<(String, f64)> = (0..p.theta.len())
        .map(|k| (theta(k), params.theta.get(k).copied().unwrap_or(f64::NAN)))
        .collect();
    entries.extend(
        lower_triangle(p.omega.dim(), p.omega.diagonal).map(|(r, c)| {
            (omega_element_label(&p.omega.eta_names, r, c), at(&params.omega.matrix, r, c))
        }),
    );
    entries.extend(
        (0..p.sigma.values.len())
            .map(|k| (sigma(k), params.sigma.values.get(k).copied().unwrap_or(f64::NAN))),
    );
    if let Some(ref iov) = p.omega_iov {
        let kappa = |k: usize| named(&iov.eta_names, k).or_else(|| named(&model.kappa_names, k));
        for (r, c) in lower_triangle(iov.dim(), iov.diagonal) {
            let label = match (kappa(r), kappa(c)) {
                (Some(a), _) if r == c => a,
                (Some(a), Some(b)) => format!("{a} ~ {b}"),
                _ if r == c => format!("KAPPA{}", r + 1),
                _ => format!("KAPPA({},{})", r + 1, c + 1),
            };
            let value = params.omega_iov.as_ref().map_or(f64::NAN, |m| at(&m.matrix, r, c));
            entries.push((label, value));
        }
    }
    if let Some(ref mix) = p.mixture {
        let drawn = params.mixture.as_ref();
        for &(class, k) in &mix.omega_override_addr {
            let nm = eta(k).unwrap_or_else(|| format!("OMEGA({},{})", k + 1, k + 1));
            let value = drawn
                .and_then(|m| m.omega.get(class))
                .map_or(f64::NAN, |o| at(&o.matrix, k, k));
            entries.push((mixture_override_label(&nm, class + 1), value));
        }
        for &(class, k) in &mix.sigma_override_addr {
            let value = drawn
                .and_then(|m| m.sigma.get(class))
                .and_then(|s| s.values.get(k).copied())
                .unwrap_or(f64::NAN);
            entries.push((mixture_override_label(&sigma(k), class + 1), value));
        }
    }
    // Same `A ~ B` spelling as `residual_correlation_names`; a correlation is
    // matched by its sigma pair, not by position.
    for c in &p.residual_correlations {
        let value = params
            .residual_correlations
            .iter()
            .find(|d| d.sigma_i == c.sigma_i && d.sigma_j == c.sigma_j)
            .map_or(f64::NAN, |d| d.rho);
        entries.push((residual_correlation_label(&p.sigma.names, c), value));
    }
    entries
}

/// The label of a `[mixture]` per-class override of the parameter labelled
/// `base`, for the 1-based `class`: `ETA_CL (class 2)` for the engine's
/// `ETA_CL_MIX2`. The one spelling of an override, read by `cov_matrix`'s rows
/// ([`cov_matrix_labels`]), `fit$held_at_bound` ([`held_at_bound_to_r`]) and
/// `fit$mixture_override_params` ([`mixture_override_params_to_r`]), so one
/// parameter has one name across the fit.
fn mixture_override_label(base: &str, class: usize) -> String {
    format!("{base} (class {class})")
}

/// `FitResult::mixture_override_params` (ferx-core #2833) as R columns, one row
/// per entry of `fit$mixture_overrides` and in its order: the override's label
/// ([`mixture_override_label`] over its base's label, with the `OMEGA(i,i)` /
/// `SIGMA(i)` fallbacks of the output-label convention), its family's
/// `[parameters]` keyword, the 1-based index of the base it overrides within
/// that family, its 1-based class, and whether the model holds it (`FIX`, or a
/// sigma override SAEM held at its initial value). No rows when the fit records
/// no descriptor per value (a bundle from before #2833): such a value cannot be
/// named, and the engine prints no row for it either.
fn mixture_override_params_to_r(result: &FitResult) -> List {
    let n_values = result.mixture_overrides.as_ref().map_or(0, Vec::len);
    let params: &[ferx_core::MixtureOverrideParam] =
        if result.mixture_override_params.len() == n_values {
            &result.mixture_override_params
        } else {
            &[]
        };
    let named = |names: &[String], k: usize| names.get(k).filter(|n| !n.is_empty()).cloned();
    let label = |p: &ferx_core::MixtureOverrideParam| {
        let base = match p.kind {
            ferx_core::ParameterKind::Omega => named(&result.eta_names, p.index)
                .unwrap_or_else(|| format!("OMEGA({},{})", p.index + 1, p.index + 1)),
            _ => named(&result.sigma_names, p.index)
                .unwrap_or_else(|| format!("SIGMA({})", p.index + 1)),
        };
        mixture_override_label(&base, p.class)
    };
    list!(
        parameter = params.iter().map(label).collect::<Vec<String>>(),
        kind = params.iter().map(|p| p.kind.keyword().to_string()).collect::<Vec<String>>(),
        index = params.iter().map(|p| p.index as i32 + 1).collect::<Vec<i32>>(),
        class = params.iter().map(|p| p.class as i32).collect::<Vec<i32>>(),
        fixed = params.iter().map(|p| p.fixed).collect::<Vec<bool>>()
    )
}

/// Column-major lower triangle of an `n`-square matrix, `row >= col`, as
/// `pack_params` packs a block; one entry per column when `diagonal`.
fn lower_triangle(n: usize, diagonal: bool) -> impl Iterator<Item = (usize, usize)> {
    (0..n).flat_map(move |c| (c..if diagonal { c + 1 } else { n }).map(move |r| (r, c)))
}

/// The label of omega element `(r, c)` (0-based, `r >= c`): the bare eta name on
/// the diagonal, `ROW ~ COL` off it, `OMEGA(i,j)` when an eta it needs has no
/// name. The one spelling of an omega element, read by both `cov_matrix`'s rows
/// ([`cov_matrix_labels`]) and `se_omega`'s names ([`se_omega_labels`]), so the
/// two cannot drift apart (ferx-r #722).
fn omega_element_label(eta_names: &[String], r: usize, c: usize) -> String {
    let eta = |k: usize| eta_names.get(k).filter(|n| !n.is_empty());
    match (eta(r), eta(c)) {
        (Some(a), _) if r == c => a.clone(),
        (Some(a), Some(b)) => format!("{a} ~ {b}"),
        _ => format!("OMEGA({},{})", r + 1, c + 1),
    }
}

/// The names of a fit's `se_omega` (ferx-r #722), read from the fit alone so a
/// reloaded fit gets them without its model: `n_eta` entries are the diagonal,
/// `n_eta (n_eta + 1) / 2` the block's lower triangle in [`lower_triangle`]
/// order. Empty for any other length, which R leaves unnamed.
fn se_omega_labels(eta_names: &[String], n_eta: usize, n_se: usize) -> Vec<String> {
    let diagonal = if n_se == n_eta {
        true
    } else if n_se == n_eta * (n_eta + 1) / 2 {
        false
    } else {
        return Vec::new();
    };
    lower_triangle(n_eta, diagonal)
        .map(|(r, c)| omega_element_label(eta_names, r, c))
        .collect()
}

/// The structured warnings that carry a `details` payload (ferx-core #2268), each
/// as its `WarningEntry` JSON (`severity`, `category`, `message`,
/// `source_method`, `details`): exactly what ferx-core writes to a `.fitrx`
/// `fit.json:warning_details`, so R keeps them in that one shape, in memory and
/// on disk. Every other entry is rebuilt from its message, as ferx-core's loader
/// rebuilds it. A `WarningEntry` is enums, strings and a `serde_json::Value`,
/// which always serialise; a diagnostic never fails the fit it rides on.
fn warning_details_json(entries: &[ferx_core::WarningEntry]) -> Vec<String> {
    entries
        .iter()
        .filter(|e| e.details.is_some())
        .filter_map(|e| serde_json::to_string(e).ok())
        .collect()
}

/// What the fit list holds beyond the `FitResult` itself: the fields read from
/// the data and the model, which a fresh fit and a loaded one get from different
/// places. [`fit_result_to_list`] fills it from the live population and parse, and
/// [`ferx_rust_load_fit`] from the bundle, which may hold no `data.csv` and a model
/// this build cannot parse. Everything else in the list comes from the `FitResult`,
/// by one code path, so a loaded fit matches a fresh one by construction.
struct FitView {
    /// The `sdtab` columns. The numbers in `ID` are not read: R gets the subjects' text.
    sdtab: Vec<(String, Vec<f64>)>,
    /// Each `sdtab` row's subject (0-based), which its `ID` cell names.
    sdtab_subjects: Vec<usize>,
    /// Each subject's occasion label per observation row, for `ebe_kappas`.
    occasions: Vec<Vec<u32>>,
    individual_estimates: Robj,
    theta_levels: Robj,
    covariate_stats: Robj,
    cov_fixed: Vec<bool>,
    cov_labels: Vec<String>,
    model_structure: Robj,
    /// The fit's `.fitrx` bundle as raw bytes, or `NULL` when it could not be built.
    bundle: Robj,
    /// Why there is no `bundle`, or `NULL`.
    bundle_error: Robj,
}

/// The list a fresh fit returns: the fit, its data and model, and its bundle.
fn fit_result_to_list(
    result: &FitResult,
    population: &Population,
    model: &CompiledModel,
    bindings: &ParseBindings,
    model_text: &str,
) -> std::result::Result<List, String> {
    // The view is of what the bytes hold, so the two agree.
    let writable = writable_fit(result);
    let result = writable.as_ref();
    let cov_matrix_dim = result.covariance_matrix.as_ref().map_or(0, |m| m.nrows() as i32);
    let sdtab = ferx_core::io::output::sdtab(result, population);
    // A fit that cannot be serialized is still a fit, so this does not fail it:
    // R warns, and only `ferx_save_fit()` refuses.
    let bytes = ferx_core::io::fitrx::save_fit_to_bytes(
        result,
        population,
        model_text,
        ferx_core::io::fitrx::SaveFitOptions::default(),
    )
    .map_err(|e| e.to_string())
    .and_then(|bytes| bundle_with_entries(&bytes, &sdtab_entries(result, &sdtab)?));
    let (bundle, bundle_error): (Robj, Robj) = match bytes {
        Ok(bytes) => (Raw::from_bytes(&bytes).into(), r_null()),
        Err(e) => (r_null(), e.into()),
    };
    let view = FitView {
        sdtab_subjects: sdtab_row_subjects(result),
        sdtab,
        occasions: population.subjects.iter().map(|s| s.occasions.clone()).collect(),
        individual_estimates: build_individual_estimates(result, population, model),
        theta_levels: level_bindings_to_r(
            model,
            &bindings.levels,
            &result.profiled_blocks,
            &held_theta_indices(result),
            &result.theta_names,
            &result.theta,
            result.covariance_matrix.as_ref(),
            result.sir_resamples_packed.as_deref(),
        )?,
        covariate_stats: covariate_stats_to_r(&bindings.covariate_stats),
        cov_fixed: with_step_held(
            cov_matrix_held(model, &result.theta_fixed, cov_matrix_dim),
            &result.cov_fixed,
        ),
        cov_labels: cov_matrix_labels(model, cov_matrix_dim),
        model_structure: model_structure_list(model),
        bundle,
        bundle_error,
    };
    fit_view_to_list(result, view)
}

/// Every θ the covariance step reports no standard error for: the θ entries of
/// `FitResult::held_at_bound` (ferx-core #2797) whatever their reason, plus
/// `profiled_levels_at_bound` (#2112), which a fit from before #2797 carries
/// alone. `fit$theta_levels` gives each of them an NA `se` (#737 review,
/// finding 2), as `fit$estimates` and `print()` do.
fn held_theta_indices(result: &FitResult) -> Vec<usize> {
    let mut held: Vec<usize> = result
        .held_at_bound
        .iter()
        // A `[mixture]` override entry (#2809) names its base by kind + index;
        // it is not the base, so it never marks the base as held.
        .filter(|h| h.class.is_none() && h.kind == ferx_core::ParameterKind::Theta)
        .map(|h| h.index)
        .collect();
    for &k in &result.profiled_levels_at_bound {
        if !held.contains(&k) {
            held.push(k);
        }
    }
    held
}

/// `FitResult::held_at_bound` (ferx-core #2797) as R columns: the parameter's
/// name, its family's `[parameters]` keyword, its 1-based index within the
/// family, the reason's token (`profiled_bound`, `collapsed_at_guard`, or
/// `unknown` for one a later ferx added), and the 1-based `[mixture]` class of a
/// per-class override (#2809), NA for a base parameter. An override row's
/// `kind`/`index` name the base it overrides; it is not that base's row. It is
/// labelled as `cov_matrix_labels` labels it, `ETA_CL (class 2)` for the
/// engine's `ETA_CL_MIX2`, so one parameter has one name across the fit.
fn held_at_bound_to_r(held: &[ferx_core::HeldAtBound]) -> List {
    let label = |h: &ferx_core::HeldAtBound| match h.class {
        None => h.name.clone(),
        Some(c) => {
            let base = h.name.strip_suffix(&format!("_MIX{c}")).unwrap_or(&h.name);
            mixture_override_label(base, c)
        }
    };
    list!(
        parameter = held.iter().map(label).collect::<Vec<String>>(),
        kind = held.iter().map(|h| h.kind.keyword().to_string()).collect::<Vec<String>>(),
        index = held.iter().map(|h| h.index as i32 + 1).collect::<Vec<i32>>(),
        reason = held.iter().map(|h| h.reason.as_str().to_string()).collect::<Vec<String>>(),
        // NA_integer_ is i32::MIN in R.
        class = held
            .iter()
            .map(|h| h.class.map_or(i32::MIN, |c| c as i32))
            .collect::<Vec<i32>>()
    )
}

/// `FitResult::starts` (ferx-core #2867) as R columns, one row per start of a
/// multi-start fit, in start order; no rows for a single-start fit. `start` is
/// the engine's index, `0` the model file's own initial values, so a row matches
/// the start the `multi_start` warning line names. A number or string the engine
/// leaves unset (a failed start's OFV, status and error code) is `NA`.
/// `status_reasons` and `theta` are one vector per start, which R holds as list
/// columns; `theta` is in `theta_names` order and empty for a failed start.
fn starts_to_r(starts: &[ferx_core::StartRecord]) -> List {
    let num = |v: Option<f64>| v.map_or_else(Rfloat::na, Rfloat::from);
    let text = |v: &Option<String>| v.as_deref().map_or(Rstr::na(), Rstr::from);
    list!(
        start = starts.iter().map(|s| s.start as i32).collect::<Vec<i32>>(),
        ofv = starts.iter().map(|s| num(s.ofv)).collect::<Doubles>(),
        penalized = starts.iter().map(|s| s.penalized).collect::<Vec<bool>>(),
        objective = starts.iter().map(|s| num(s.objective)).collect::<Doubles>(),
        converged = starts.iter().map(|s| s.converged).collect::<Vec<bool>>(),
        status = starts.iter().map(|s| text(&s.status)).collect::<Strings>(),
        status_reasons = List::from_values(starts.iter().map(|s| s.status_reasons.clone())),
        n_iterations = starts.iter().map(|s| s.n_iterations as i32).collect::<Vec<i32>>(),
        wall_time_secs = starts.iter().map(|s| s.wall_time_secs).collect::<Vec<f64>>(),
        theta = List::from_values(starts.iter().map(|s| s.theta.clone())),
        selected = starts.iter().map(|s| s.selected).collect::<Vec<bool>>(),
        error = starts.iter().map(|s| text(&s.error)).collect::<Strings>(),
        error_code = starts.iter().map(|s| text(&s.error_code)).collect::<Strings>()
    )
}

/// The fit list, for a fresh fit and a loaded one alike.
fn fit_view_to_list(result: &FitResult, view: FitView) -> std::result::Result<List, String> {
    // Theta
    let theta_names: Vec<String> = result.theta_names.clone();
    let theta_values: Vec<f64> = result.theta.clone();

    // Omega as flat matrix (row-major)
    let n_eta = result.omega.nrows();
    let mut omega_flat: Vec<f64> = Vec::with_capacity(n_eta * n_eta);
    for i in 0..n_eta {
        for j in 0..n_eta {
            omega_flat.push(result.omega[(i, j)]);
        }
    }

    // SE vectors
    let se_theta: Vec<f64> = result.se_theta.clone().unwrap_or_default();
    let se_omega: Vec<f64> = result.se_omega.clone().unwrap_or_default();
    let se_sigma: Vec<f64> = result.se_sigma.clone().unwrap_or_default();

    // SDTAB as data frame
    let sdtab = sdtab_to_dataframe(result, &view.sdtab, &view.sdtab_subjects)?;

    // Covariate table (NULL unless the model declared a `[covariates]` block).
    let covtab = covtab_to_dataframe(result.covariate_table.as_ref());
    // Per-covariate type tag ("continuous"/"categorical") as a named character
    // vector; NULL when no `[covariates]` block. Lets R treat categoricals as
    // factors etc. (the value carried by the typed declaration).
    let covariate_types = covariate_types_robj(result.covariate_table.as_ref());

    // `block_sigma` residual correlations (ferx-core #847). A plain block
    // estimates rho, so the fitted value has to reach R: everything that
    // reconstructs parameters from a fit (simulate / predict / NPDE / SIR)
    // would otherwise fall back to the model file's declared correlation.
    // Shipped as parallel vectors, the same convention as sigma/sigma_names.
    let rho_i: Vec<i32> = result
        .residual_correlations
        .iter()
        .map(|c| c.sigma_i as i32 + 1)
        .collect();
    let rho_j: Vec<i32> = result
        .residual_correlations
        .iter()
        .map(|c| c.sigma_j as i32 + 1)
        .collect();
    let rho_values: Vec<f64> = result.residual_correlations.iter().map(|c| c.rho).collect();
    // A FIX-flag vector whose length does not match the correlations (only a
    // hand-built FitResult has one; the engine always fills it) reads as all
    // free, as in core's validation and `residual_correlations_from_fit`, so
    // the fit object and the from-fit paths agree on what was estimated (#486).
    let rho_fixed: Vec<bool> = if result.residual_correlation_fixed.len()
        == result.residual_correlations.len()
    {
        result.residual_correlation_fixed.clone()
    } else {
        vec![false; result.residual_correlations.len()]
    };
    let se_rho: Vec<f64> = result
        .se_residual_correlations
        .clone()
        .unwrap_or_default();
    // Labels follow the off-diagonal convention; see `residual_correlation_label`.
    let rho_names: Vec<String> = result
        .residual_correlations
        .iter()
        .map(|c| residual_correlation_label(&result.sigma_names, c))
        .collect();

    // Warnings
    let warnings: Vec<String> = result.warnings.clone();
    // Structured warnings as four parallel vectors (severity / category /
    // message / source_method), following the same parallel-array convention
    // as sigma / sigma_names / sigma_types. Severity is lowercased so the R
    // side can match on "critical" / "warning" / "info" directly.
    // source_method is empty string when None (no chain prefix was stripped).
    let warnings_severity: Vec<String> = result
        .warnings_structured
        .iter()
        .map(|w| format!("{:?}", w.severity).to_lowercase())
        .collect();
    let warnings_category: Vec<String> = result
        .warnings_structured
        .iter()
        // ferx-core #780 made `category` a typed `WarningCode`; `as_str()` yields the
        // canonical snake_case token the R side matches on (was a bare String before).
        .map(|w| w.category.as_str().to_string())
        .collect();
    let warnings_message: Vec<String> = result
        .warnings_structured
        .iter()
        .map(|w| w.message.clone())
        .collect();
    let warnings_source_method: Vec<String> = result
        .warnings_structured
        .iter()
        .map(|w| w.source_method.clone().unwrap_or_default())
        .collect();

    let method_label = result.method.label();
    let method_chain: Vec<String> = result
        .method_chain
        .iter()
        .map(|m| m.label().to_string())
        .collect();

    // SIR CIs flattened as [lo1, hi1, lo2, hi2, ...]; empty vector => not computed.
    let flatten_ci = |ci: &Option<Vec<(f64, f64)>>| -> Vec<f64> {
        ci.as_ref()
            .map(|v| v.iter().flat_map(|(lo, hi)| [*lo, *hi]).collect())
            .unwrap_or_default()
    };
    let sir_ess: f64 = result.sir_ess.unwrap_or(f64::NAN);
    let sir_ci_theta = flatten_ci(&result.sir_ci_theta);
    let sir_ci_omega = flatten_ci(&result.sir_ci_omega);
    let sir_ci_sigma = flatten_ci(&result.sir_ci_sigma);
    // ferx-core #1705: one interval per IOV kappa variance, in kappa_names order;
    // empty for a model with no kappa.
    let sir_ci_kappa = flatten_ci(&result.sir_ci_kappa);

    // SIR resamples flattened row-major as a length-(n_resamples * n_packed)
    // vector; (sir_resamples_n, sir_resamples_dim) lets R re-shape on read.
    // Empty when sir_keep_samples was off (or SIR didn't run).
    let (sir_resamples_flat, sir_resamples_n, sir_resamples_dim): (Vec<f64>, i32, i32) =
        match &result.sir_resamples_packed {
            Some(pool) if !pool.is_empty() => {
                let n = pool.len();
                let d = pool[0].len();
                let mut v = Vec::with_capacity(n * d);
                for row in pool {
                    v.extend_from_slice(row);
                }
                (v, n as i32, d as i32)
            }
            _ => (Vec::new(), 0i32, 0i32),
        };
    let sir_resamples_columns = sir_resamples_columns_to_r(result.sir_resamples_columns.as_deref());

    // Importance Sampling (IMP) diagnostics. Surfaced as a nested named list
    // when the chain ended with an `imp` stage; NULL otherwise. The flat
    // `(ids, ess_frac)` pair lets the R side rebuild a data frame without
    // hitting extendr's data-frame-in-list limitations.
    let importance_sampling: Robj = match &result.importance_sampling {
        Some(is) => {
            let kappa_treatment_str: &'static str = match is.kappa_treatment {
                KappaTreatment::NotApplicable => "not_applicable",
                KappaTreatment::FixedAtMode => "fixed_at_mode",
                KappaTreatment::Marginalized => "marginalized",
            };
            let low_ess_ids: Vec<String> =
                is.low_ess_subjects.iter().map(|(id, _)| id.clone()).collect();
            let low_ess_frac: Vec<f64> =
                is.low_ess_subjects.iter().map(|(_, f)| *f).collect();
            list!(
                minus2_log_likelihood = is.minus2_log_likelihood,
                mc_standard_error = is.mc_standard_error,
                // n_samples is usize in ferx-core; cast to f64 (rather than
                // i32) so a user-set `imp_samples > i32::MAX` can't silently
                // wrap to a negative number when bridged to R.
                n_samples = is.n_samples as f64,
                proposal_df = is.proposal_df,
                ess_min = is.ess_min,
                ess_median = is.ess_median,
                adapt_passes = is.adapt_passes as f64,
                kappa_treatment = kappa_treatment_str,
                low_ess_subject_ids = low_ess_ids,
                low_ess_subject_frac = low_ess_frac,
            )
            .into()
        }
        None => ().into(),
    };

    // IMPMAP per-iteration parameter trace — flat vectors that the R side
    // reassembles into a data.frame.  NULL when `impmap_trace = false` or a
    // non-IMPMAP method was used.
    let impmap_trace: Robj = match &result.impmap_trace {
        Some(trace) => {
            let n = trace.rows.len();
            let iterations: Vec<f64> = trace.rows.iter().map(|r| r.iteration as f64).collect();
            let ofvs: Vec<f64> = trace.rows.iter().map(|r| r.ofv).collect();

            // Per-theta columns.
            let n_theta = if n > 0 { trace.rows[0].theta.len() } else { 0 };
            let mut theta_cols: Vec<Vec<f64>> = vec![Vec::with_capacity(n); n_theta];
            for row in &trace.rows {
                for (j, v) in row.theta.iter().enumerate() {
                    if j < n_theta {
                        theta_cols[j].push(*v);
                    }
                }
            }

            // Per-omega-LT columns.
            let n_omega = if n > 0 { trace.rows[0].omega_lower_tri.len() } else { 0 };
            let mut omega_cols: Vec<Vec<f64>> = vec![Vec::with_capacity(n); n_omega];
            for row in &trace.rows {
                for (j, v) in row.omega_lower_tri.iter().enumerate() {
                    if j < n_omega {
                        omega_cols[j].push(*v);
                    }
                }
            }

            // Per-sigma columns.
            let n_sigma = if n > 0 { trace.rows[0].sigma.len() } else { 0 };
            let mut sigma_cols: Vec<Vec<f64>> = vec![Vec::with_capacity(n); n_sigma];
            for row in &trace.rows {
                for (j, v) in row.sigma.iter().enumerate() {
                    if j < n_sigma {
                        sigma_cols[j].push(*v);
                    }
                }
            }

            // Flatten column data + names for the R side to unpack.
            let mut col_data: Vec<Vec<f64>> = Vec::new();
            let mut col_names: Vec<String> = Vec::new();
            col_names.push("ITERATION".to_string());
            col_data.push(iterations);
            for (j, col) in theta_cols.into_iter().enumerate() {
                col_names.push(trace.theta_names.get(j).cloned().unwrap_or_else(|| format!("THETA{}", j + 1)));
                col_data.push(col);
            }
            for (j, col) in omega_cols.into_iter().enumerate() {
                col_names.push(trace.omega_names.get(j).cloned().unwrap_or_else(|| format!("OMEGA{}", j + 1)));
                col_data.push(col);
            }
            for (j, col) in sigma_cols.into_iter().enumerate() {
                col_names.push(trace.sigma_names.get(j).cloned().unwrap_or_else(|| format!("SIGMA{}", j + 1)));
                col_data.push(col);
            }
            col_names.push("OBJ".to_string());
            col_data.push(ofvs);

            // Flatten all columns into one Vec<f64> + dimension metadata so the
            // R side can matrix(flat, nrow=n, ncol=n_cols, byrow=FALSE).
            let n_cols = col_data.len() as i32;
            let n_rows = n as i32;
            let flat: Vec<f64> = col_data.into_iter().flatten().collect();

            list!(
                flat = flat,
                n_rows = n_rows,
                n_cols = n_cols,
                col_names = col_names,
            )
            .into()
        }
        None => ().into(),
    };

    // Bayes posterior summary (`method = bayes`). Per-parameter summaries are
    // packed as parallel vectors so the R side can build a data frame without
    // hitting extendr's list-of-records limitations.
    let bayes: Robj = match &result.bayes {
        Some(b) => {
            let names: Vec<String> = b.summaries.iter().map(|s| s.name.clone()).collect();
            let mean: Vec<f64> = b.summaries.iter().map(|s| s.mean).collect();
            let sd: Vec<f64> = b.summaries.iter().map(|s| s.sd).collect();
            let q025: Vec<f64> = b.summaries.iter().map(|s| s.q025).collect();
            let median: Vec<f64> = b.summaries.iter().map(|s| s.median).collect();
            let q975: Vec<f64> = b.summaries.iter().map(|s| s.q975).collect();
            let rhat: Vec<f64> = b.summaries.iter().map(|s| s.rhat).collect();
            let ess_bulk: Vec<f64> = b.summaries.iter().map(|s| s.ess_bulk).collect();
            let ess_tail: Vec<f64> = b.summaries.iter().map(|s| s.ess_tail).collect();
            let mcse: Vec<f64> = b.summaries.iter().map(|s| s.mcse).collect();
            list!(
                n_chains = b.n_chains as f64,
                n_warmup = b.n_warmup as f64,
                n_draws_per_chain = b.n_draws_per_chain as f64,
                n_divergent = b.n_divergent as f64,
                max_rhat = b.max_rhat,
                param_names = names,
                mean = mean,
                sd = sd,
                q025 = q025,
                median = median,
                q975 = q975,
                rhat = rhat,
                ess_bulk = ess_bulk,
                ess_tail = ess_tail,
                mcse = mcse,
            )
            .into()
        }
        None => ().into(),
    };

    // Variational-inference result (`method = vi`, ferx-r #507/#508). Shipped
    // close to the engine's layout - per-subject vectors, matrices flattened
    // row-major - and shaped into `fit$vi` by `.ferx_vi_from_raw()`, which
    // `ferx_load_fit()` uses too, so a live and a reloaded fit are built the
    // same way. `ids` is the subject of each `eta_means` entry, as the
    // engine's own .fitrx writer keys `eta_posterior`.
    let vi: Robj = match &result.vi {
        Some(v) => {
            let ids: Vec<String> = (0..v.eta_means.len())
                .map(|i| {
                    result
                        .subjects
                        .get(i)
                        .map_or_else(|| "unknown".to_string(), |s| s.id.clone())
                })
                .collect();
            let rows = |m: &Vec<Vec<f64>>| -> Robj {
                Robj::from(m.iter().flatten().copied().collect::<Vec<f64>>())
            };
            let n_rows = |l: &Vec<Vec<Vec<f64>>>| -> Vec<i32> {
                l.iter().map(|m| m.len() as i32).collect()
            };
            list!(
                neg_two_elbo = v.neg_two_elbo,
                data_term = v.data_term,
                kl_term = v.kl_term,
                n_iterations = v.n_iterations as f64,
                converged = v.converged,
                family = v.family.clone(),
                n_mc_samples = v.n_mc_samples as f64,
                kl = v.kl.clone(),
                n_kl_fallback_subjects = v.n_kl_fallback_subjects as f64,
                elbo_trace = v.elbo_trace.clone(),
                objective_trace = v.objective_trace.clone(),
                ids = ids,
                eta_means = List::from_values(v.eta_means.iter().map(|m| Robj::from(m.clone()))),
                eta_covs = List::from_values(v.eta_covs.iter().map(rows)),
                eta_covs_nrow = n_rows(&v.eta_covs),
                kappa_means = List::from_values(v.kappa_means.iter().map(rows)),
                kappa_means_nrow = n_rows(&v.kappa_means),
                n_fd_subjects = v.n_fd_subjects as f64,
                elbo_tightness_ratio = v.elbo_tightness_ratio,
                superseded_by = v.superseded_by.clone().unwrap_or_default(),
            )
            .into()
        }
        None => ().into(),
    };

    // SAEM conditional-distribution summary (`conddist = true`, ferx-core #257).
    // `data` is a long-format data frame (one row per subject x eta) mirroring
    // the `conddist.csv` layout used by ferx-core's own .fitrx bundling
    // (#675); `shrinkage` is parallel to top-level `eta_names`.
    let cond_dist: Robj = match &result.cond_dist {
        Some(cd) => list!(
            data = build_cond_dist_df(result, cd),
            shrinkage = cd.shrinkage.clone(),
            nsamp = cd.nsamp as i32,
            burnin = cd.burnin as i32,
        )
        .into(),
        None => ().into(),
    };

    let trace_path: Robj = match &result.trace_path {
        Some(p) => p.clone().into(),
        None => ().into(),
    };

    // Full parameter covariance matrix (row-major flat); empty when not computed
    let (cov_matrix_flat, cov_matrix_dim): (Vec<f64>, i32) =
        match &result.covariance_matrix {
            Some(m) => {
                let n = m.nrows();
                let mut v = Vec::with_capacity(n * n);
                for i in 0..n {
                    for j in 0..n {
                        v.push(m[(i, j)]);
                    }
                }
                (v, n as i32)
            }
            None => (Vec::new(), 0i32),
        };
    // Its correlation matrix on the natural scale (ferx-core #3605), indexed like it:
    // the one `max_abs_correlation` is the largest off-diagonal of. A block Ω or κ is
    // read as its variances and covariances, not the packed Cholesky factor, and a
    // held coordinate's row and column are NaN. Empty when there is no matrix, or
    // core cannot map it: a block Ω/κ whose layout the fit does not record (an older
    // bundle), or whose Cholesky factor fails.
    let cor_matrix_flat: Vec<f64> = ferx_core::model_selection::parameter_correlation(result)
        .map(|m| m.iter().copied().collect())
        .unwrap_or_default();

    let covariance_status_str = covariance_status_str(&result.covariance_status);

    // Parameter-level correlation for block omega (row-major flat); empty when diagonal or absent
    let omega_param_corr_flat: Vec<f64> = match &result.omega_param_corr {
        Some(m) => {
            let n = m.nrows();
            let mut v = Vec::with_capacity(n * n);
            for i in 0..n {
                for j in 0..n {
                    v.push(m[(i, j)]);
                }
            }
            v
        }
        None => Vec::new(),
    };
    // Parameter-level correlation for block kappa IOV (row-major flat); empty when diagonal or absent
    let omega_iov_param_corr_flat: Vec<f64> = match &result.omega_iov_param_corr {
        Some(m) => {
            let n = m.nrows();
            let mut v = Vec::with_capacity(n * n);
            for i in 0..n {
                for j in 0..n {
                    v.push(m[(i, j)]);
                }
            }
            v
        }
        None => Vec::new(),
    };
    // Whether each BSV eta is lognormal (true) or additive/unknown (false)
    let eta_log_transformed: Vec<bool> = result.eta_log_transformed.clone();

    // IOV kappa omega (row-major flat); empty when no IOV
    let (omega_iov_flat, omega_iov_dim): (Vec<f64>, i32) = match &result.omega_iov {
        Some(m) => {
            let n = m.nrows();
            let mut v = Vec::with_capacity(n * n);
            for i in 0..n {
                for j in 0..n {
                    v.push(m[(i, j)]);
                }
            }
            (v, n as i32)
        }
        None => (Vec::new(), 0i32),
    };
    let kappa_names: Vec<String> = result.kappa_names.clone();
    let se_kappa: Vec<f64> = result.se_kappa.clone().unwrap_or_default();
    let shrinkage_kappa: Vec<f64> = result.shrinkage_kappa.clone();

    // Per-occasion kappa shrinkage (ferx-core PR #167). Empty when no IOV or
    // when the design is unbalanced and per-occasion values are unreliable.
    // Returned as a data frame: occ (1-based) + one column per kappa name.
    let shrinkage_kappa_by_occ_df: Robj = {
        let by_occ = &result.shrinkage_kappa_by_occ;
        if by_occ.is_empty() || kappa_names.is_empty() {
            ().into()
        } else {
            let n_occ = by_occ.len();
            let n_kappa = kappa_names.len();
            let occ_col: Vec<i32> = (1..=n_occ as i32).collect();
            let mut kappa_cols: Vec<Vec<f64>> = vec![Vec::with_capacity(n_occ); n_kappa];
            for occ_sh in by_occ {
                for k in 0..n_kappa {
                    kappa_cols[k].push(if k < occ_sh.len() { occ_sh[k] } else { f64::NAN });
                }
            }
            let mut pairs: Vec<(&str, Robj)> = Vec::with_capacity(1 + n_kappa);
            pairs.push(("occ", occ_col.into()));
            for (k, name) in kappa_names.iter().enumerate() {
                pairs.push((name.as_str(), kappa_cols[k].clone().into()));
            }
            let mut df = List::from_pairs(pairs);
            df.set_class(&["data.frame"]).unwrap();
            let row_names: Vec<i32> = (1..=n_occ as i32).collect();
            df.set_attrib("row.names", row_names).unwrap();
            df.into()
        }
    };

    // Parameter transform metadata (added in ferx-core PR #54; empty vecs for
    // older binaries that don't populate these fields). `eta_param_info` is in
    // [individual_parameters] statement order, so it is matched to
    // `eta_names` by name (#438); both vectors come out parallel to
    // `eta_names`, or empty when the engine classified nothing.
    let info_names: Vec<String> = result.eta_param_info.iter().map(|i| i.eta_name.clone()).collect();
    let info_types: Vec<String> = result.eta_param_info.iter()
        .map(|i| eta_param_type_str(i.param_type).to_string())
        .collect();
    let info_linked: Vec<String> = result.eta_param_info.iter()
        .map(|i| i.linked_theta.clone().unwrap_or_default())
        .collect();
    let (eta_param_types, eta_linked_theta) =
        eta_info_by_name(&result.eta_names, &info_names, &info_types, &info_linked);
    // Scale of each IOV kappa (ferx-core #1643), parallel to `kappa_names`;
    // empty on a result that predates it.
    let kappa_param_types: Vec<String> = result.kappa_param_types.iter()
        .map(|t| eta_param_type_str(*t).to_string())
        .collect();
    let theta_transforms: Vec<String> = result.theta_transform.iter().map(|t| {
        match t {
            ferx_core::types::ThetaTransform::Identity         => "identity",
            ferx_core::types::ThetaTransform::Log              => "log",
            ferx_core::types::ThetaTransform::Logit            => "logit",
            ferx_core::types::ThetaTransform::LogitProbability => "logit_probability",
        }.to_string()
    }).collect();
    // EBE kappas as a data frame: ID, OCC, KAPPA_1, ...
    // Rows: one per (subject, occasion); empty when no IOV.
    // - ID: original subject identifier (matches sdtab).
    // - OCC: core's label for each kappa-hat (`FitResult::ebe_kappa_occasions`,
    //   ferx-core #3424). Core orders a subject's groups observation occasions
    //   first, then dose-only, pk-only and reset ones, so a label rebuilt from
    //   the observations alone is wrong past them (ferx-r #836). A bundle
    //   written before #3424 carries no labels: its first groups are the
    //   observation occasions in first-seen order, which the population still
    //   gives exactly, and any further group's label is unknown, so NA.
    let ebe_kappas_df: Robj = if result.ebe_kappas.is_empty() || kappa_names.is_empty() {
        ().into()
    } else {
        let n_kappa = kappa_names.len();
        let mut ids: Vec<String> = Vec::new();
        let mut occs: Vec<i32> = Vec::new();
        let mut kappa_cols: Vec<Vec<f64>> = vec![Vec::new(); n_kappa];
        for (si, subj_kappas) in result.ebe_kappas.iter().enumerate() {
            let labels: Vec<u32> = match result.ebe_kappa_occasions.get(si) {
                Some(labels) => labels.clone(),
                None => {
                    let mut seen: Vec<u32> = Vec::new();
                    for &occ in view.occasions.get(si).map_or(&[][..], Vec::as_slice) {
                        if !seen.contains(&occ) {
                            seen.push(occ);
                        }
                    }
                    seen
                }
            };
            for (oi, kappa_vec) in subj_kappas.iter().enumerate() {
                ids.push(result.subjects[si].id.clone());
                // i32::MIN is R's NA_integer_.
                occs.push(labels.get(oi).map_or(i32::MIN, |&o| o as i32));
                for k in 0..n_kappa {
                    kappa_cols[k].push(if k < kappa_vec.len() { kappa_vec[k] } else { f64::NAN });
                }
            }
        }
        let n_rows = ids.len();
        let mut pairs: Vec<(&str, Robj)> = Vec::new();
        pairs.push(("ID", subject_id_column(ids)));
        pairs.push(("OCC", occs.into()));
        for (k, name) in kappa_names.iter().enumerate() {
            pairs.push((name.as_str(), kappa_cols[k].clone().into()));
        }
        let mut df = List::from_pairs(pairs);
        df.set_class(&["data.frame"]).unwrap();
        let row_names: Vec<i32> = (1..=n_rows as i32).collect();
        df.set_attrib("row.names", row_names).unwrap();
        df.into()
    };

    // Nested levels (ferx-core #1082 PR4): each level's kappa estimates once per
    // group of it, where `ebe_kappas` repeats a study kappa on every arm.
    let ebe_kappas_by_level = build_ebe_kappas_by_level(result);

    // Per-subject EBE etas: ID + one column per BSV eta (named).
    let ebe_etas_df: Robj = build_ebe_etas(result);

    // Every subject's ID, verbatim and in fit order - the rows of `ebe_etas`,
    // but present on a fit without random effects too, where `ebe_etas` is
    // NULL and `sdtab$ID` is a number (ferx-r #550). Read from the
    // `FitResult` itself, as `ebe_etas` and `sdtab` are, not from the
    // population a caller re-read (ferx-r #554).
    let subject_ids: Vec<String> = result.subjects.iter().map(|sr| sr.id.clone()).collect();

    // The engine's per-subject result, one row per subject in fit order: what
    // ferx-core's .fitrx writer puts in ebes.csv, and how many sdtab rows each
    // subject owns (ferx-r #540, #554).
    let subject_summary_df: Robj = build_subject_summary(result);

    // Per-subject individual parameter estimates: ID + one column per
    // [individual_parameters] declaration. Computed by evaluating the block at
    // the subject's BSV eta + zero kappas + covariates, in the subject's fitted
    // mixture class, so each value is the subject's typical (kappa-free)
    // parameter under the model's covariate effects. Per-occasion variation
    // lives in `ebe_kappas`.
    let individual_estimates_df: Robj = view.individual_estimates;

    // Pre-compute Option<Vec<f64>> fields as Robj (list! macro can't infer
    // From<Option<Vec<f64>>> because Vec<f64> has multiple ToVectorValue impls).
    let obs_time_range_robj: Robj = match result.obs_time_range {
        Some((lo, hi)) => vec![lo, hi].into(),
        None => ().into(),
    };
    let final_gradient_robj: Robj = match &result.final_gradient {
        Some(g) => g.clone().into(),
        None => ().into(),
    };
    // NULL exactly when `final_gradient` is, as the engine keeps them.
    let final_gradient_source_robj: Robj = match &result.final_gradient_source {
        Some(s) => s.clone().into(),
        None => ().into(),
    };

    // Data-selection exclusion summary (None → NULL; Some → named list).
    let exclusions_robj: Robj = match &result.exclusions {
        Some(ex) => list!(
            n_records_total      = ex.n_records_total as i32,
            n_obs_excluded       = ex.n_obs_excluded as i32,
            n_dose_excluded      = ex.n_dose_excluded as i32,
            n_other_excluded     = ex.n_other_excluded as i32,
            excluded_subject_ids = ex.excluded_subject_ids.clone(),
            fired_ignore         = ex.fired_ignore.clone(),
            fired_accept         = ex.fired_accept.clone(),
        ).into(),
        None => ().into(),
    };

    // -- Model-selection surface (ferx-core #1177) --
    //
    // The ingredients an automated search needs to rank and gate a candidate,
    // shipped rather than re-derived in R because each needs engine internals
    // R does not get: the free-parameter tally by Delattre class (the packed
    // held mask), the outer optimizer's own init-escape verdict, the boundary
    // predicate's structured warning categories, and - for a block Omega - the
    // Cholesky Jacobian that puts the covariance matrix back on the natural
    // theta / Omega / sigma scale before correlations are read off it.
    // `ferx_bic()` computes the four BIC variants in R from `bic_inputs`, so a
    // `.fitrx` bundle written by any writer ranks the same way.
    let bic_inputs = list!(
        n_obs = result.bic_inputs.n_obs as i32,
        theta_random = result.bic_inputs.theta_random as i32,
        theta_fixed = result.bic_inputs.theta_fixed as i32,
        omega = result.bic_inputs.omega as i32,
        kappa = result.bic_inputs.kappa as i32,
        sigma = result.bic_inputs.sigma as i32,
        sigma_random = result.bic_inputs.sigma_random
    );

    // Parameter priors (ferx-core #254). `ofv` is the *penalized* objective once
    // a `prior(...)` is declared; the two halves and the per-parameter report are
    // shipped beside it so R can tell the data likelihood from the penalty -
    // AIC/BIC are computed from `ofv_data`, and `ferx_sir()` has to hand the
    // engine the data half rather than the penalized total (ferx-r #366).
    // For a model that declares no prior, `ofv_data == ofv`, `ofv_prior == 0`
    // and the report is NULL.
    let prior_summary = prior_summary_to_dataframe(result);

    // "" when the engine recorded none; read back by `fit_skeleton`.
    let reader_settings_json = result
        .reader_settings
        .as_ref()
        .map(serde_json::to_string)
        .transpose()
        .map_err(|e| format!("cannot record `fit$reader_settings`: {e}"))?
        .unwrap_or_default();
    let population_fingerprint_json = result
        .population_fingerprint
        .as_ref()
        .map(serde_json::to_string)
        .transpose()
        .map_err(|e| format!("cannot record `fit$population_fingerprint`: {e}"))?
        .unwrap_or_default();

    // How the fit was scored (ferx-core #1805 / #1758) and the optimizer's exact
    // packed estimate, each NULL when the engine recorded none: handed back by
    // `ferx_covariance()` / `ferx_sir()` so they repeat the in-fit steps
    // (ferx-r #511 / #472).
    let null = || Robj::from(());
    let scoring_settings = match &result.scoring_settings {
        Some(s) => scoring_settings_to_r(s)?,
        None => null(),
    };
    let sir_settings = match &result.sir_settings {
        Some(s) => sir_settings_to_r(s)?,
        None => null(),
    };
    let packed_estimate = result
        .packed_estimate
        .clone()
        .map(Robj::from)
        .unwrap_or_else(null);
    let mixture_overrides = result
        .mixture_overrides
        .clone()
        .map(Robj::from)
        .unwrap_or_else(null);
    // ferx-core #2833: each override's standard error, on the scale of its value
    // (a class variance, a class sigma), and what names its row.
    let se_mixture_overrides = result
        .se_mixture_overrides
        .clone()
        .map(Robj::from)
        .unwrap_or_else(null);
    let mixture_override_params = mixture_override_params_to_r(result);

    // One row per theta level-block level (ferx-r #370), with its fitted value
    // (#430) and its se and SIR interval (#528); zero rows for a model with no
    // level block.
    let theta_levels = view.theta_levels;
    // ferx-core #2799: the usability verdict beside `converged`, computed by the
    // engine from the result's own fields on every call - so a reloaded or
    // re-covarianced fit gets it fresh, and R holds no rule of its own.
    let status = result.status();

    Ok(list!(
        converged = result.converged,
        // `converged`, `converged_with_issues` or `not_converged`.
        status = status.token(),
        // The console's spelling of it: `CONVERGED WITH ISSUES`.
        status_label = status.label(),
        // Each reason in the engine's fixed order (`budget_spent`,
        // `condition_number`, `collapsed_at_guard: ETA_KA`); empty when none.
        status_reasons = status.reasons().iter().map(|r| r.label()).collect::<Vec<String>>(),
        // The two inputs to the verdict core does not derive from other fields
        // (ferx-r #736): the outer optimizer spent its evaluation budget, and no
        // stage estimated (`maxiter = 0`, or a standalone imp/agq eval-only chain).
        eval_budget_spent = result.eval_budget_spent,
        evaluation_only = result.evaluation_only,
        method = method_label,
        method_chain = method_chain,
        // The interaction flag the fit's objective ran under, which SAEM, IMP
        // and Gauss-Newton inherit rather than fix (ferx-r #591); the post-hoc
        // steps hand it back to the engine.
        interaction = result.interaction,
        ofv = result.ofv,
        ofv_data = result.ofv_data,
        ofv_prior = result.ofv_prior,
        prior_summary = prior_summary,
        // ferx-core #2973: `None` (NA here) when the reported objective is not a
        // likelihood - a SAEM fit under the default `saem_ofv = saem`, a VI fit
        // with no final OFV - or is not finite.
        aic = result.aic.map_or_else(|| Robj::from(Rfloat::na()), Robj::from),
        bic = result.bic.map_or_else(|| Robj::from(Rfloat::na()), Robj::from),
        // What a SAEM fit's `ofv` is (ferx-core #2973); NULL when `ofv` is the
        // FOCE/Laplace objective (`saem_ofv = focei`, every other method).
        saem_objective = saem_objective_to_r(result.saem_objective.as_ref()),
        bic_inputs = bic_inputs,
        left_init = result.left_init,
        stationary_start = result.stationary_start,
        stalled_at_init = ferx_core::model_selection::stalled_at_init(result),
        estimate_near_boundary = ferx_core::model_selection::estimate_near_boundary(result),
        max_abs_correlation =
            ferx_core::model_selection::max_abs_correlation(result).unwrap_or(f64::NAN),
        n_subjects = result.n_subjects as i32,
        n_obs = result.n_obs as i32,
        n_parameters = result.n_parameters as i32,
        n_iterations = result.n_iterations as i32,
        theta = theta_values,
        theta_levels = theta_levels,
        // The level blocks the fit solved for rather than searched (ferx-core
        // #1065), in declaration order; empty for a fit without one.
        profiled_blocks = result.profiled_blocks.clone(),
        // The profiled levels the covariance step held on their declared bound
        // (ferx-core #2112), by θ name: no standard error for them, the others
        // conditional on them. Empty for a fit with none.
        profiled_levels_at_bound = theta_names_at(&theta_names, &result.profiled_levels_at_bound),
        // Every coordinate the covariance step reports no standard error for
        // (ferx-core #2797): a profiled level on its declared bound, or a
        // parameter collapsed onto the engine's internal guard. Columns
        // `parameter`, `kind`, `index` (1-based, within its family) and
        // `reason`; R makes it a data frame.
        held_at_bound = held_at_bound_to_r(&result.held_at_bound),
        // What each start of a multi-start fit did (ferx-core #2867); no rows
        // for a single-start fit. R makes it a data frame.
        starts = starts_to_r(&result.starts),
        // The `[covariate_model]` statistics the fit was bound with (ferx-r
        // #412); empty for a model that states none symbolically.
        covariate_stats = view.covariate_stats,
        theta_names = theta_names,
        omega = omega_flat,
        omega_dim = n_eta as i32,
        sigma = result.sigma.clone(),
        sigma_names = result.sigma_names.clone(),
        // Per-sigma component type — "proportional" or "additive". Parallel
        // to `sigma` and `sigma_names`. The R layer uses this to decide
        // whether to display CV% (proportional) or just SD/variance
        // (additive) for each component without re-deriving from
        // `model_structure$residual`. See ferx-core#57 for the YAML
        // counterpart.
        sigma_types = result
            .sigma_types
            .iter()
            .map(|t| match t {
                SigmaType::Proportional => "proportional".to_string(),
                SigmaType::Additive => "additive".to_string(),
            })
            .collect::<Vec<_>>(),
        se_theta = se_theta,
        // `se_omega`'s names, in `cov_matrix`'s spelling (ferx-r #722).
        se_omega_labels = se_omega_labels(&result.eta_names, n_eta, se_omega.len()),
        se_omega = se_omega,
        se_sigma = se_sigma,
        // Per-parameter FIX flags, parallel to `theta`, the omega diagonal and
        // `sigma` (ferx-r #436).
        theta_fixed = result.theta_fixed.clone(),
        omega_fixed = result.omega_fixed.clone(),
        sigma_fixed = result.sigma_fixed.clone(),
        sdtab = sdtab,
        warnings = warnings,
        warnings_severity = warnings_severity,
        warnings_category = warnings_category,
        warnings_message = warnings_message,
        warnings_source_method = warnings_source_method,
        warning_details = warning_details_json(&result.warnings_structured),
        sir_ess = sir_ess,
        sir_ci_theta = sir_ci_theta,
        sir_ci_omega = sir_ci_omega,
        sir_ci_sigma = sir_ci_sigma,
        sir_ci_kappa = sir_ci_kappa,
        sir_resamples = sir_resamples_flat,
        sir_resamples_n = sir_resamples_n,
        sir_resamples_dim = sir_resamples_dim,
        sir_resamples_columns = sir_resamples_columns,
        importance_sampling = importance_sampling,
        impmap_trace = impmap_trace,
        bayes = bayes,
        vi = vi,
        cond_dist = cond_dist,
        trace_path = trace_path,
        ebe_convergence_warnings = result.ebe_convergence_warnings as i32,
        max_unconverged_subjects = result.max_unconverged_subjects as i32,
        total_ebe_fallbacks = result.total_ebe_fallbacks as i32,
        covariance_status = covariance_status_str,
        // ferx-core #1382: the estimator that produced the covariance matrix,
        // "" when there is none (ferx-r #659).
        covariance_method = covariance_method_label(result.covariance_method),
        shrinkage_eta = result.shrinkage_eta.clone(),
        shrinkage_eps = result.shrinkage_eps,
        wall_time_secs = result.wall_time_secs,
        // The covariance step's own share of it; a profiled fit's includes the
        // re-solve of its levels at the estimates (ferx-core #2214).
        covariance_wall_time_secs = result.covariance_wall_time_secs,
        model_name = declared_model_name(&result.model_name).to_string(),
        ferx_version = result.ferx_version.clone(),
        cov_matrix = cov_matrix_flat,
        cov_matrix_dim = cov_matrix_dim,
        cor_matrix = cor_matrix_flat,
        cov_fixed = view.cov_fixed,
        cov_labels = view.cov_labels,
        cov_eigenvalues = result.cov_eigenvalues.clone().unwrap_or_default(),
        cov_condition_number = result.cov_condition_number.unwrap_or(f64::NAN),
        // Packed Omega / kappa layout (ferx-core #1177). `.fitrx` bundles
        // carry these so `natural_scale_covariance()` can undo the Cholesky
        // parameterisation on a reload; NA when the engine didn't record it.
        omega_is_diagonal = result.omega_is_diagonal,
        kappa_is_diagonal = result.kappa_is_diagonal,
        // Fitted `block_sigma` correlations, parallel vectors (see above).
        // These are packed *after* sigma in the covariance matrix, so R needs
        // the count to label its trailing coordinates as well.
        residual_correlation_i = rho_i,
        residual_correlation_j = rho_j,
        residual_correlation_rho = rho_values,
        residual_correlation_fixed = rho_fixed,
        residual_correlation_names = rho_names,
        se_residual_correlation = se_rho,
        omega_iov = omega_iov_flat,
        omega_iov_dim = omega_iov_dim,
        kappa_names = kappa_names,
        // Per-kappa FIX flags, parallel to `kappa_names` (ferx-r #436).
        kappa_fixed = result.kappa_fixed.clone(),
        se_kappa = se_kappa,
        shrinkage_kappa = shrinkage_kappa,
        shrinkage_kappa_by_occ = shrinkage_kappa_by_occ_df,
        ebe_kappas = ebe_kappas_df,
        // The level each kappa is drawn at, parallel to `kappa_names`, on a
        // model with nested levels (ferx-core #1082); empty otherwise, a single
        // `level` included.
        kappa_levels = result.kappa_levels.clone(),
        ebe_kappas_by_level = ebe_kappas_by_level,
        ebe_etas = ebe_etas_df,
        subject_ids = subject_ids,
        subject_summary = subject_summary_df,
        individual_estimates = individual_estimates_df,
        model_structure = view.model_structure,
        bundle = view.bundle,
        bundle_error = view.bundle_error,
        omega_param_corr = omega_param_corr_flat,
        omega_iov_param_corr = omega_iov_param_corr_flat,
        eta_log_transformed = eta_log_transformed,
        eta_param_types = eta_param_types,
        eta_linked_theta = eta_linked_theta,
        kappa_param_types = kappa_param_types,
        eta_names = result.eta_names.clone(),
        theta_transforms = theta_transforms,
        // Each theta's declared lower bound (-Inf when unbounded), and whether
        // each sigma is an SD on the log scale under log-transform-both-sides
        // (ferx-core #3236); empty when the result predates them. The log
        // scale decides a sigma's CV% in print.ferx_fit(); the bounds are a
        // list field only (an additive ETA prints a range, ferx-core #3250).
        theta_lower = result.theta_lower.clone(),
        sigma_log_scale = result.sigma_log_scale.clone(),
        // Whether each sigma is scaled per observation (a `weight =`, a magnitude
        // expression or a `power(...)` exponent; ferx-core #3251): such a sigma
        // prints no CV%. Empty when the result predates it.
        sigma_magnitude = result.sigma_magnitude.clone(),
        // Resolved gradient methods reported by the engine. `gradient_method_inner`
        // tracks the per-subject EBE gradient (what the user's `gradient` argument
        // controls — Auto resolves to AD or FD at fit time based on build and model
        // shape); `gradient_method_outer` tracks the population-level optimizer's
        // gradient (always FD or N/A today). Strings come from
        // `GradientMethodKind::as_str`: "Enzyme AD", "finite differences", "N/A".
        gradient_method_inner = result.gradient_method_inner.clone(),
        gradient_method_outer = result.gradient_method_outer.clone(),
        // Source-file provenance. `ferx_sir(fit)` reads these to re-parse
        // the model + data and verify SHA-256 hashes; empty strings mean
        // the fit didn't carry them (e.g. older binaries, or a path the
        // hasher couldn't read).
        model_path = result.model_path.clone().unwrap_or_default(),
        data_path = result.data_path.clone().unwrap_or_default(),
        model_hash = result.model_hash.clone().unwrap_or_default(),
        data_hash = result.data_hash.clone().unwrap_or_default(),
        // The IOV occasion rule the fit ran with (ferx-core #1783), in the
        // `settings = list(iov_occasion = ...)` spelling; "" when the engine
        // recorded none. `ferx_sir()` / `ferx_covariance()` hand it back
        // (ferx-r #512).
        iov_occasion = result.iov_occasion.as_ref().map(iov_occasion_to_r).unwrap_or_default(),
        // How the fit read its data and what it read (ferx-core #1685), as
        // opaque JSON: R compares neither, it hands both back so a post-hoc
        // step re-reads the fit's rows and the engine verifies them (ferx-r
        // #462).
        reader_settings = reader_settings_json,
        population_fingerprint = population_fingerprint_json,
        scoring_settings = scoring_settings,
        sir_settings = sir_settings,
        packed_estimate = packed_estimate,
        // A [mixture] fit's fitted per-class Omega/Sigma override values, in
        // the engine's order (ferx-core #1765); NULL for any other fit.
        mixture_overrides = mixture_overrides,
        se_mixture_overrides = se_mixture_overrides,
        mixture_override_params = mixture_override_params,
        uses_sde = result.uses_sde,
        // Whether the fit integrated an `[odes]` system, and whether that system
        // was instead solved exactly by the matrix exponential at the final
        // estimates, with no segment falling back to integration (ferx-core
        // #2021). `print()` reports the exact route; `.fitrx` bundles keep both.
        uses_ode_solver = result.uses_ode_solver,
        ode_linear_exact = result.ode_linear_exact,
        saem_n_subjects_hmc = result.saem_n_subjects_hmc.map(|n| n as i32),
        // The numerical M-step optimizer `mstep_optimizer = auto` resolved to
        // (ferx-core #3001); NULL when no numerical M-step ran.
        mstep_optimizer_used = result.mstep_optimizer_used.clone().map_or_else(|| Robj::from(()), Robj::from),
        dw_statistic = result.dw_statistic,
        iwres_lag1_r = result.iwres_lag1_r,
        // Per-parameter flag: true when the user wrote `(sd)` in the model
        // file for that omega/sigma/kappa line. R printers can use these to
        // annotate estimates with "[initial specified as SD]".
        omega_init_as_sd = result.omega_init_as_sd.clone(),
        sigma_init_as_sd = result.sigma_init_as_sd.clone(),
        kappa_init_as_sd = result.kappa_init_as_sd.clone(),
        // Sample-size-weighted IOV (ferx-core #1031): `kappa K ~ g2 weight = NARM`
        // means `kappa_ik ~ N(0, Omega_IOV / N_ik)`. `kappa_weights[i]` is the
        // weight expression as written (NA when kappa i is unweighted) and
        // `kappa_weight_typical[i]` the median weight over this dataset's
        // subject-occasions, so R can report the effective SD `g/sqrt(N)` next to
        // the estimate - which stays the *unweighted* g^2. Both are empty for a
        // model with no weighted kappa.
        kappa_weights = result.kappa_weights.clone(),
        kappa_weight_typical = result.kappa_weight_typical.clone(),
        // `[covariate_nn]` blocks from the model file (Phase A M1 of ferx-core's
        // DCM plan). One R sub-list per NN; empty list when the `nn` feature is
        // off or no NN blocks are declared. Inspectable in R as
        // `fit$neural_networks[[1]]$shape`, etc.
        neural_networks = neural_networks_list(result),
        // Engine diagnostics (Step 3 — ferx-core feature-parity).
        // saem_mu_ref_m_step_evals_saved: M-step OFV evaluations avoided by
        //   mu-referencing; NULL (NA) for non-SAEM fits.
        // covariance_n_evals_estimated: estimated OFV calls needed for the
        //   covariance step on large models; NULL when not computed.
        // n_threads_used: actual thread count the engine used.
        // nlopt_missing_algorithms: NLopt algorithm names not available on
        //   this platform (empty on most builds).
        saem_mu_ref_m_step_evals_saved = result.saem_mu_ref_m_step_evals_saved.map(|x| x as f64),
        covariance_n_evals_estimated   = result.covariance_n_evals_estimated.map(|x| x as f64),
        n_threads_used                 = result.n_threads_used as i32,
        nlopt_missing_algorithms       = result.nlopt_missing_algorithms.clone(),
        // ── runlog fields (ferx-core#172) ──────────────────────────────────
        // model_text: verbatim .ferx source; NULL for in-memory fits.
        model_text = result.model_text.clone(),
        // theta_init / omega_init / sigma_init: initial estimates before optimisation.
        theta_init = result.theta_init.clone(),
        omega_init = {
            let m = &result.omega_init;
            let n = m.nrows();
            let mut v = Vec::with_capacity(n * n);
            for i in 0..n { for j in 0..n { v.push(m[(i, j)]); } }
            v
        },
        omega_init_dim = result.omega_init.nrows() as i32,
        sigma_init = result.sigma_init.clone(),
        // obs_time_range: c(min_time, max_time) or NULL.
        obs_time_range = obs_time_range_robj,
        // final_gradient: the optimizer's own gradient, or for BOBYQA one computed
        // after the fit, exact where the model allows it and else a central
        // difference; NULL for built-in BFGS and SAEM. final_gradient_source says
        // which: "optimizer", "analytic" or "finite_difference" (ferx-core #997).
        final_gradient = final_gradient_robj,
        final_gradient_source = final_gradient_source_robj,
        // ── run-settings fields (ferx-core#172 Step 7) ────────────────────
        // optimizer: human-readable label string.
        optimizer_label   = result.optimizer.clone(),
        n_starts          = result.n_starts as i32,
        multi_start_seed  = result.multi_start_seed.map(|s| s as f64),
        saem_seed         = result.saem_seed.map(|s| s as f64),
        sir_seed_used     = result.sir_seed.map(|s| s as f64),
        imp_seed          = result.imp_seed.map(|s| s as f64),
        bloq_method_label = result.bloq_method.clone(),
        outer_maxiter     = result.outer_maxiter as i32,
        outer_gtol        = result.outer_gtol,
        inits_from_nca    = result.inits_from_nca.clone(),
        // covariate_names: character vector of non-standard data columns.
        covariate_names   = result.covariate_names.clone(),
        // input_columns: all CSV header names in file order (analogous to NONMEM $INPUT).
        input_columns     = result.input_columns.clone(),
        // exclusions: NULL when no [data_selection] filter was active; otherwise a named
        // list with counts and fired-condition strings (mirrors ExclusionSummary).
        exclusions        = exclusions_robj,
        // covtab: per-input-row covariate table (ID, TIME, EVID + declared
        // covariate columns); NULL unless the model declares a [covariates] block.
        covtab            = covtab,
        // covariate_types: named char vector covariate -> "continuous"/"categorical".
        covariate_types   = covariate_types
    ))
}

/// Build the R-side `neural_networks` list from `result.neural_networks`.
/// Empty list when the `nn` feature is off (each NN's info doesn't exist
/// on FitResult in that build). Each sub-list mirrors `NeuralNetworkInfo`
/// plus a `weights` vector of the trained values for downstream rendering
/// (e.g. a `print()` method or a heatmap).
#[cfg(feature = "nn")]
fn neural_networks_list(result: &FitResult) -> Robj {
    let mut out: Vec<Robj> = Vec::with_capacity(result.neural_networks.len());
    let mut names: Vec<String> = Vec::with_capacity(result.neural_networks.len());
    for nn in &result.neural_networks {
        let weights: Vec<f64> = result.theta
            [nn.weights_offset..nn.weights_offset + nn.n_weights]
            .to_vec();
        let entry = list!(
            name = nn.name.clone(),
            shape = nn.shape.iter().map(|s| *s as i32).collect::<Vec<i32>>(),
            hidden_activation = nn.hidden_activation.clone(),
            output_activation = nn.output_activation.clone(),
            n_weights = nn.n_weights as i32,
            weights_offset = nn.weights_offset as i32,
            input_names = nn.input_names.clone(),
            output_names = nn.output_names.clone(),
            weights = weights,
        );
        names.push(nn.name.clone());
        out.push(entry.into());
    }
    let mut list = List::from_values(out);
    let _ = list.set_names(&names);
    list.into()
}

/// Empty list when the `nn` feature isn't built. Keeps the R-side schema
/// stable (callers always see `fit$neural_networks` as a list) so they can
/// `length(fit$neural_networks)` without branching on build features.
#[cfg(not(feature = "nn"))]
fn neural_networks_list(_result: &FitResult) -> Robj {
    let v: Vec<Robj> = Vec::new();
    List::from_values(v).into()
}

// -- Helper: resolve eta column names, falling back to ETA1..ETAn when
// `result.eta_names` doesn't match the model's actual eta count. Shared by
// every per-subject/per-eta data frame builder below.
fn resolve_eta_names(result: &FitResult, n_eta: usize) -> Vec<String> {
    if result.eta_names.len() == n_eta {
        result.eta_names.clone()
    } else {
        (0..n_eta).map(|i| format!("ETA{}", i + 1)).collect()
    }
}

/// A data frame of `columns`, `nrow` rows each, laid out as R's `data.frame()`
/// lays it out (compact automatic row names, `c(NA, -nrow)`), without calling
/// R. extendr's `data_frame!` evaluates `data.frame` from the global
/// environment, where a user's own `data.frame` shadows base's and the glue
/// then panics (#778 review finding 5, #780); `tools/check-glue-r-lookups.sh`
/// keeps that macro, and every other global-environment lookup, out of
/// `src/rust/src/`.
fn r_data_frame(columns: Vec<(&str, Robj)>, nrow: usize) -> Robj {
    // `data.frame()` refuses columns of unequal length; building the list by
    // hand would not, and would hand R a malformed frame. A real `assert!`,
    // not `debug_assert!`, since R builds the glue in release: every caller
    // runs inside `entry()`, so a failure is an R error naming the column.
    let nrow_i32 = i32::try_from(nrow).expect("internal: data frame rows exceed i32::MAX");
    for (name, col) in &columns {
        assert!(col.len() == nrow, "internal: column `{name}` has {} rows, the table {nrow}", col.len());
    }
    let mut df = List::from_pairs(columns);
    df.set_class(&["data.frame"]).unwrap();
    // `i32::MIN` is R's NA_integer_; `data.frame()` gives 0 rows `integer(0)`.
    let row_names: Vec<i32> = if nrow == 0 { Vec::new() } else { vec![i32::MIN, -nrow_i32] };
    df.set_attrib("row.names", row_names).unwrap();
    df.into()
}

// -- Helper: assemble a data.frame Robj from named columns, setting the
// class and row.names attributes every builder below needs.
//
// Unlike `r_data_frame`, the row names are set as `1:nrow`, which R stores as
// `c(NA, +nrow)`: row names that are not automatic. `identical()` cannot tell
// the two apart, but `as.matrix()` keeps these as rownames "1".."n" and drops
// automatic ones, and `serialize()` differs - so every caller keeps this
// spelling rather than moving to `r_data_frame` (#780). This builder never
// calls R either, so it needs no change for a shadowed `data.frame`.
fn finish_df(pairs: Vec<(&str, Robj)>, nrow: usize) -> Robj {
    let mut df = List::from_pairs(pairs);
    df.set_class(&["data.frame"]).unwrap();
    let row_names: Vec<i32> = (1..=nrow as i32).collect();
    df.set_attrib("row.names", row_names).unwrap();
    df.into()
}

// -- Helper: per-parameter prior report as a data frame (ferx-core #254) --
//
// One row per priored coordinate, NULL when the model declares no `prior(...)`.
// `prior_value` / `estimate` / `prior_lower_95` / `prior_upper_95` are on the
// declared scale; `shift_in_prior_sds` and `penalty` are in packed space, and
// the penalties sum to `ofv_prior`.
fn prior_summary_to_dataframe(result: &FitResult) -> Robj {
    let n = result.prior_summary.len();
    if n == 0 {
        return ().into();
    }
    let name: Vec<String> = result.prior_summary.iter().map(|p| p.name.clone()).collect();
    let prior_value: Vec<f64> = result.prior_summary.iter().map(|p| p.prior_value).collect();
    let estimate: Vec<f64> = result.prior_summary.iter().map(|p| p.estimate).collect();
    let shift: Vec<f64> = result
        .prior_summary
        .iter()
        .map(|p| p.shift_in_prior_sds)
        .collect();
    let penalty: Vec<f64> = result.prior_summary.iter().map(|p| p.penalty).collect();
    let family: Vec<String> = result
        .prior_summary
        .iter()
        .map(|p| p.family.clone())
        .collect();
    let lower: Vec<f64> = result
        .prior_summary
        .iter()
        .map(|p| p.prior_lower_95)
        .collect();
    let upper: Vec<f64> = result
        .prior_summary
        .iter()
        .map(|p| p.prior_upper_95)
        .collect();
    finish_df(
        vec![
            ("name", name.into()),
            ("prior_value", prior_value.into()),
            ("estimate", estimate.into()),
            ("shift_in_prior_sds", shift.into()),
            ("penalty", penalty.into()),
            ("family", family.into()),
            ("prior_lower_95", lower.into()),
            ("prior_upper_95", upper.into()),
        ],
        n,
    )
}

// -- Helper: per-level kappa estimates of a nested-level fit --
//
// `FitResult::ebe_kappas_by_level` (ferx-core #1082 PR4) as a named list, one
// data frame per level, outermost first: `ID` (the subject, verbatim),
// `GROUP` (1-based, the subject's groups of the level in first-record order),
// one column per label column of the level's path (`STUDY`, `ARM`), then one
// per kappa at the level. The columns of ferx-core's `ebes_kappa_<LEVEL>.csv`.
// NULL for a fit without nested levels.
fn build_ebe_kappas_by_level(result: &FitResult) -> Robj {
    if result.ebe_kappas_by_level.is_empty() {
        return ().into();
    }
    let mut names: Vec<String> = Vec::new();
    let mut frames: Vec<Robj> = Vec::new();
    for level in &result.ebe_kappas_by_level {
        let mut ids: Vec<String> = Vec::new();
        let mut group: Vec<i32> = Vec::new();
        let mut labels: Vec<Vec<f64>> = vec![Vec::new(); level.columns.len()];
        let mut kappa: Vec<Vec<f64>> = vec![Vec::new(); level.kappa_names.len()];
        for (sr, groups) in result.subjects.iter().zip(&level.groups) {
            for (gi, g) in groups.iter().enumerate() {
                ids.push(sr.id.clone());
                group.push(gi as i32 + 1);
                for (c, col) in labels.iter_mut().enumerate() {
                    col.push(g.labels.get(c).copied().unwrap_or(f64::NAN));
                }
                for (k, col) in kappa.iter_mut().enumerate() {
                    col.push(g.kappa.get(k).copied().unwrap_or(f64::NAN));
                }
            }
        }
        let n_rows = ids.len();
        let mut pairs: Vec<(&str, Robj)> = vec![("ID", subject_id_column(ids)), ("GROUP", group.into())];
        for (name, col) in level.columns.iter().zip(labels) {
            pairs.push((name.as_str(), col.into()));
        }
        for (name, col) in level.kappa_names.iter().zip(kappa) {
            pairs.push((name.as_str(), col.into()));
        }
        let mut df = List::from_pairs(pairs);
        df.set_class(&["data.frame"]).unwrap();
        let row_names: Vec<i32> = (1..=n_rows as i32).collect();
        df.set_attrib("row.names", row_names).unwrap();
        names.push(level.level.clone());
        frames.push(df.into());
    }
    List::from_names_and_values(names, frames).unwrap().into()
}

// -- Helper: build per-subject EBE eta data frame --
//
// Returns a data.frame with one row per subject and columns ID + one column
// per BSV eta (named after the model's eta declarations). Returns NULL when
// there are no subjects or the model declares no etas.
fn build_ebe_etas(result: &FitResult) -> Robj {
    let n_subj = result.subjects.len();
    if n_subj == 0 {
        return ().into();
    }
    let n_eta = result.subjects[0].eta.len();
    if n_eta == 0 {
        return ().into();
    }

    let eta_names = resolve_eta_names(result, n_eta);

    let mut ids: Vec<String> = Vec::with_capacity(n_subj);
    let mut eta_cols: Vec<Vec<f64>> = (0..n_eta).map(|_| Vec::with_capacity(n_subj)).collect();

    for sr in &result.subjects {
        ids.push(sr.id.clone());
        for k in 0..n_eta {
            eta_cols[k].push(sr.eta.get(k).copied().unwrap_or(f64::NAN));
        }
    }

    let mut pairs: Vec<(&str, Robj)> = Vec::new();
    pairs.push(("ID", subject_id_column(ids)));
    for k in 0..n_eta {
        pairs.push((eta_names[k].as_str(), eta_cols[k].clone().into()));
    }
    finish_df(pairs, n_subj)
}

// -- Helper: the engine's per-subject result as a data frame --
//
// One row per `result.subjects`, in fit order: `ID`, `ofv_contribution` and
// `n_obs` as ferx-core's `write_ebes_csv` writes them, `n_obs_discrete`, the
// subject's discrete (binary) observation records, and `n_obs_tte`, its
// time-to-event records (ferx-core #901). `io::output::sdtab` writes each
// subject's `n_obs` Gaussian rows in subject order, then each subject's
// `n_obs_discrete` discrete rows, then each subject's `n_obs_tte` TTE rows,
// so these counts say which subject owns every sdtab row - read back from the ID
// number, the rows of two adjacent subjects with the same number run
// together, and a subject without observations has none (ferx-r #540). The
// .fitrx writer reads them from here, not from sdtab, whose `N_OBS` is blank
// on discrete rows (ferx-r #554). NULL for a fit with no subjects.
fn build_subject_summary(result: &FitResult) -> Robj {
    let n_subj = result.subjects.len();
    if n_subj == 0 {
        return ().into();
    }
    let ids: Vec<String> = result.subjects.iter().map(|sr| sr.id.clone()).collect();
    let ofv: Vec<f64> = result.subjects.iter().map(|sr| sr.ofv_contribution).collect();
    // `sdtab` writes `ipred.len()` rows per subject, and this is `n_obs`, which
    // the engine's post-fit pass sets to `subject.observations.len()`, the same
    // observations `ipred` is computed over (`api/postfit.rs`). Were the two
    // ever to differ, the counts would not add up to `nrow(sdtab)` and the R
    // writer would fall back to grouping rows by the ID number.
    let n_obs: Vec<i32> = result.subjects.iter().map(|sr| sr.n_obs as i32).collect();
    let n_discrete: Vec<i32> = result
        .subjects
        .iter()
        .map(|sr| sr.discrete_rows.len() as i32)
        .collect();
    // The subject's time-to-event residual rows (ferx-core #901), which
    // `sdtab` appends after every discrete row.
    let n_tte: Vec<i32> = result
        .subjects
        .iter()
        .map(|sr| sr.tte_rows.len() as i32)
        .collect();
    finish_df(
        vec![
            ("ID", subject_id_column(ids)),
            ("ofv_contribution", ofv.into()),
            ("n_obs", n_obs.into()),
            ("n_obs_discrete", n_discrete.into()),
            ("n_obs_tte", n_tte.into()),
        ],
        n_subj,
    )
}

// -- Helper: build long-format SAEM conditional-distribution data frame --
//
// One row per subject x eta: ID, ETA, COND_MEAN, COND_SD, COND_MODE (mode is
// the existing EBE on `SubjectResult.eta`, mirroring ferx-core's own
// `conddist.csv` .fitrx layout, #675). Returns NULL when there are no
// subjects or the model declares no etas.
fn build_cond_dist_df(result: &FitResult, cd: &CondDist) -> Robj {
    let n_subj = result.subjects.len();
    if n_subj == 0 {
        return ().into();
    }
    let n_eta = result.subjects[0].eta.len();
    if n_eta == 0 {
        return ().into();
    }

    let eta_names = resolve_eta_names(result, n_eta);

    let mut ids: Vec<String> = Vec::with_capacity(n_subj * n_eta);
    let mut etas: Vec<String> = Vec::with_capacity(n_subj * n_eta);
    let mut cond_mean: Vec<f64> = Vec::with_capacity(n_subj * n_eta);
    let mut cond_sd: Vec<f64> = Vec::with_capacity(n_subj * n_eta);
    let mut cond_mode: Vec<f64> = Vec::with_capacity(n_subj * n_eta);

    for (si, sr) in result.subjects.iter().enumerate() {
        for k in 0..n_eta {
            ids.push(sr.id.clone());
            etas.push(eta_names[k].clone());
            cond_mean.push(cd.cond_mean.get(si).and_then(|v| v.get(k)).copied().unwrap_or(f64::NAN));
            cond_sd.push(cd.cond_sd.get(si).and_then(|v| v.get(k)).copied().unwrap_or(f64::NAN));
            cond_mode.push(sr.eta.get(k).copied().unwrap_or(f64::NAN));
        }
    }

    let mut pairs: Vec<(&str, Robj)> = Vec::new();
    pairs.push(("ID", subject_id_column(ids)));
    pairs.push(("ETA", etas.into()));
    pairs.push(("COND_MEAN", cond_mean.into()));
    pairs.push(("COND_SD", cond_sd.into()));
    pairs.push(("COND_MODE", cond_mode.into()));
    finish_df(pairs, n_subj * n_eta)
}

// -- Helper: build per-subject individual parameter data frame --
//
// Returns a data.frame with one row per subject and columns ID + one column
// per `[individual_parameters]` declaration (in declaration order). Each cell
// is the value ferx-core's `indiv_param_value_map` produces for that name at
// the subject's EBE eta + zero kappas + covariates, in the subject's fitted
// mixture class. Returns NULL when there are no subjects or the model declares
// no user-facing individual parameters.
//
// Values come from the by-name API (ferx-core #1356), not from
// `PkParams.values[pk_indices[i]]`: on an analytical model a top-level name the
// `[structural_model]` line does not bind carries a placeholder `pk_indices`
// entry of 0, so the slot read returned CL's value for it (an intermediate such
// as `TVCL = THCL * 3`, or a modeled dose `D{n}` / `R{n}`).
//
// The map also drops the parameters the parser synthesizes (`__ferx_ro_*` for a
// direct theta/eta reference in a Form-C readout, `__ferx_pktime_*` for
// `pk(...=TIME)`), which are internal and must not surface as columns - so the
// column list is `indiv_param_names` restricted to the map's keys.
//
// TIME is fixed at 0.0: the table is one row per subject, so there is no row
// time to evaluate at. A parameter that reads the `TIME` built-in (ferx-core
// #610) is therefore reported at TIME = 0, unlike the per-row sdtab echo.
fn build_individual_estimates(
    result: &FitResult,
    population: &Population,
    model: &CompiledModel,
) -> Robj {
    let n_subj = result.subjects.len();
    if n_subj == 0 {
        return ().into();
    }
    let n_eta = model.n_eta;
    let n_kappa = model.n_kappa;
    // `SubjectResult::mixest` is already 1-based (ferx-core writes `mixest + 1`
    // onto it in `api/fit.rs`), which is the convention `indiv_param_value_map`
    // wants. It panics on class 0 or a class past the model's count, so a class
    // out of range - a hand-built or deserialised fit - falls back to `None`
    // rather than aborting across the FFI boundary.
    let n_classes = model.mixture.as_ref().map_or(1, |m| m.n_classes);

    let mut ids: Vec<String> = Vec::with_capacity(n_subj);
    let mut eta_buf: Vec<f64> = vec![0.0; n_eta + n_kappa];
    let mut maps: Vec<HashMap<String, f64>> = Vec::with_capacity(n_subj);

    for (si, sr) in result.subjects.iter().enumerate() {
        let subj = &population.subjects[si];
        ids.push(subj.id.clone());

        for k in 0..n_eta {
            eta_buf[k] = sr.eta.get(k).copied().unwrap_or(0.0);
        }
        for k in 0..n_kappa {
            eta_buf[n_eta + k] = 0.0;
        }
        let mix_class = sr.mixest.filter(|&k| k >= 1 && k <= n_classes);
        maps.push(model.indiv_param_value_map(
            &result.theta,
            &eta_buf,
            &subj.covariates,
            0.0,
            mix_class,
        ));
    }

    // Declaration order, minus whatever the map dropped as internal. The key set
    // is the same for every subject, so the first map decides the columns.
    let columns: Vec<&str> = model
        .indiv_param_names
        .iter()
        .map(String::as_str)
        .filter(|name| maps[0].contains_key(*name))
        .collect();
    if columns.is_empty() {
        return ().into();
    }

    // An individual parameter named `ID` would be a second `ID` column, and
    // `$ID` / a join on it would read whichever R picks: the key keeps its name
    // and the parameter becomes `ID.1` (#764 review, finding 2).
    let raw: Vec<String> = std::iter::once("ID".to_string())
        .chain(columns.iter().map(|c| c.to_string()))
        .collect();
    let labels = unique_column_names(&raw);
    let mut pairs: Vec<(&str, Robj)> = Vec::with_capacity(columns.len() + 1);
    pairs.push((labels[0].as_str(), subject_id_column(ids)));
    for (j, &name) in columns.iter().enumerate() {
        let values: Vec<f64> = maps
            .iter()
            .map(|m| m.get(name).copied().unwrap_or(f64::NAN))
            .collect();
        pairs.push((labels[j + 1].as_str(), values.into()));
    }
    let mut df = List::from_pairs(pairs);
    df.set_class(&["data.frame"]).unwrap();
    let row_names: Vec<i32> = (1..=n_subj as i32).collect();
    df.set_attrib("row.names", row_names).unwrap();
    df.into()
}

/// `fit$sdtab`: the numeric columns as they are, and `ID` the text of each row's
/// subject in `subjects` (#786), never the number core's table holds for it.
fn sdtab_to_dataframe(
    fit: &FitResult,
    cols: &[(String, Vec<f64>)],
    subjects: &[usize],
) -> std::result::Result<Robj, String> {
    if cols.is_empty() {
        return Ok(().into());
    }
    let n_rows = cols[0].1.len();
    if subjects.len() != n_rows {
        return Err(format!(
            "internal: the sdtab has {n_rows} rows but names the subjects of {} rows",
            subjects.len()
        ));
    }
    if let Some((row, &si)) = subjects.iter().enumerate().find(|&(_, &si)| si >= fit.subjects.len()) {
        return Err(format!(
            "internal: sdtab row {} names subject {} of a fit with {} subjects",
            row + 1,
            si + 1,
            fit.subjects.len()
        ));
    }

    let mut pairs: Vec<(&str, Robj)> = Vec::new();
    for (name, values) in cols {
        if name == "ID" {
            pairs.push(("ID", subject_id_column(subjects.iter().map(|&si| &fit.subjects[si].id))));
        } else {
            pairs.push((name.as_str(), values.clone().into()));
        }
    }

    // Build data frame via list + class attribute
    let mut df = List::from_pairs(pairs);
    df.set_class(&["data.frame"]).unwrap();

    let row_names: Vec<i32> = (1..=n_rows as i32).collect();
    df.set_attrib("row.names", row_names).unwrap();

    Ok(df.into())
}

/// Convert a ferx-core `CovariateTable` into an R data.frame, or `NULL` when the
/// model declared no `[covariates]` block. Columns: `ID` (character), `TIME`
/// (numeric), `EVID` (integer), then one numeric column per declared covariate.
/// One row per input dataset record (including dose / EVID rows). Missing
/// covariate values are returned as `NA`.
fn covtab_to_dataframe(table: Option<&ferx_core::CovariateTable>) -> Robj {
    let Some(table) = table else {
        return ().into();
    };

    let n_rows = table.rows.len();
    let ids: Vec<String> = table.rows.iter().map(|r| r.id.clone()).collect();
    let times: Vec<f64> = table.rows.iter().map(|r| r.time).collect();
    let evids: Vec<i32> = table.rows.iter().map(|r| r.evid as i32).collect();

    let mut pairs: Vec<(&str, Robj)> = vec![
        ("ID", subject_id_column(ids)),
        ("TIME", times.into()),
        ("EVID", evids.into()),
    ];
    // One column per declared covariate, in declaration order (parallel to
    // each row's `values`). Checked indexing (`get`) so a hypothetical short
    // row can't panic across the FFI boundary, and missing values (`NaN`) map
    // to R's `NA_real_` rather than surfacing as `NaN`.
    for (ci, name) in table.names.iter().enumerate() {
        let col: Doubles = table
            .rows
            .iter()
            .map(|r| match r.values.get(ci).copied() {
                Some(v) if !v.is_nan() => Rfloat::from(v),
                _ => Rfloat::na(),
            })
            .collect();
        pairs.push((name.as_str(), col.into()));
    }

    let mut df = List::from_pairs(pairs);
    df.set_class(&["data.frame"]).unwrap();
    let row_names: Vec<i32> = (1..=n_rows as i32).collect();
    df.set_attrib("row.names", row_names).unwrap();

    df.into()
}

/// Per-covariate type tag as a named R character vector (covariate name ->
/// "continuous"/"categorical"), or `NULL` when the model declared no
/// `[covariates]` block. Carries the typed declaration through to R (e.g. so a
/// categorical covariate can be treated as a factor downstream) — the value the
/// numeric `covtab` columns alone don't convey.
fn covariate_types_robj(table: Option<&ferx_core::CovariateTable>) -> Robj {
    let Some(table) = table else {
        return ().into();
    };
    let labels: Vec<String> = table.kinds.iter().map(|k| k.label().to_string()).collect();
    let names: Vec<&str> = table.names.iter().map(|s| s.as_str()).collect();
    let mut robj: Robj = labels.into();
    robj.set_attrib("names", names).unwrap();
    robj
}

/// Panic with `msg`, to exercise the panic path from a test.
///
/// extendr's own wrapper hands a panic's text to `throw_r_error`
/// (`extendr-macros-0.9.0/src/wrappers.rs:285`), so a panic carrying a `%` had
/// the same two failures a raise did (#388), and `entry` catches the unwind
/// before extendr sees it. The panics that are reachable through a dataset
/// today are not a durable fixture for that - FeRx-NLME/ferx-core#1487 turns
/// the measured one into an `Err` - so the test drives this instead.
///
/// The one sentinel, `"<non-string payload>"`, panics with a payload that is
/// neither `&str` nor `String`. That is `panic_message`'s third arm, the only
/// raise-position message whose text this package writes itself, and the only
/// one that depends on `entry` still being `#[track_caller]`. Reaching it takes
/// a `panic_any`, which nothing in the engine does; a sentinel here costs no
/// extra entry point.
///
/// @param msg Text to panic with, or `"<non-string payload>"` for a panic that
///   carries no text at all
/// @return Never returns; the panic arrives in R as an error
/// @keywords internal
#[extendr]
fn ferx_rust_test_panic(msg: &str) -> Robj {
    entry(move || -> Result<Robj, String> {
        if msg == "<non-string payload>" {
            std::panic::panic_any(0u8);
        }
        panic!("{msg}");
    })
}

/// Every `[block]` name this build of the engine recognises.
///
/// The engine's block names are closed-world (ferx-core #1040): a header that
/// is not in this list is rejected at parse time with `E_UNKNOWN_BLOCK`. The R
/// side reads the list from here rather than keeping its own copy — the
/// duplicated vector this replaces had drifted, and reported valid blocks
/// (`covariates`, `event_model`, `simulation`, ...) as unknown sections.
///
/// The engine filters out a block whose cargo feature is off, so the list
/// depends on how ferx-core was compiled. This package always compiles it with
/// `survival` and `markov` (ferx-r #755), so every feature-gated block
/// (`event_model`, `binary_model`, `count_model`, `markov_model`) is in the
/// list. Absence is still not the same as "the engine does not know this
/// name" - a gated-off block is recognised at parse time and rejected with
/// `E_BLOCK_FEATURE_DISABLED`, not `E_UNKNOWN_BLOCK`. Callers that map
/// this list onto a "valid sections" report should take the reason for a
/// header being absent from the engine's diagnostics rather than assuming it
/// is unknown.
///
/// @return Character vector of block names, sorted.
/// @export
#[extendr]
fn ferx_rust_known_blocks() -> Vec<String> {
    entry(move || {
        Ok(ferx_core::known_block_names()
            .into_iter()
            .map(String::from)
            .collect())
    })
}

/// Every estimation method, for `ferx_rust_fit_option_keys()`.
const FIT_OPTION_METHODS: [EstimationMethod; 10] = [
    EstimationMethod::Foce,
    EstimationMethod::FoceI,
    EstimationMethod::FoceGn,
    EstimationMethod::FoceGnHybrid,
    EstimationMethod::Saem,
    EstimationMethod::Imp,
    EstimationMethod::Impmap,
    EstimationMethod::Bayes,
    EstimationMethod::Laplace,
    EstimationMethod::Vi,
];

/// Exhaustive on purpose: a method the engine adds fails to compile here
/// until it is listed in `FIT_OPTION_METHODS`, so its keys cannot be left out.
#[allow(dead_code)]
fn fit_option_method_listed(m: EstimationMethod) {
    match m {
        EstimationMethod::Foce
        | EstimationMethod::FoceI
        | EstimationMethod::FoceGn
        | EstimationMethod::FoceGnHybrid
        | EstimationMethod::Saem
        | EstimationMethod::Imp
        | EstimationMethod::Impmap
        | EstimationMethod::Bayes
        | EstimationMethod::Laplace
        | EstimationMethod::Vi => {}
    }
}

/// The `[data_selection]` keys. The engine has no public list of these; they
/// mirror the exemption in ferx-core's `apply_fit_option` arm guard.
const FIT_OPTION_DATA_SELECTION_KEYS: [&str; 3] = ["ignore", "accept", "ignore_subjects"];

/// Every `settings` key the engine's `apply_fit_option` accepts.
///
/// The union of `framework_keys()`, every method's `method_specific_keys()`
/// and the three `[data_selection]` keys. ferx-core's own guard pins every
/// `apply_fit_option` arm to one of those lists, with the data-selection keys
/// as its one exemption, so the union is the full accepted set. The R tests
/// compare it with the `settings` entry of `?ferx_fit` (ferx-r #509): a key
/// added to the engine without R docs then fails CI instead of going quietly
/// undocumented.
///
/// @return Character vector of keys, sorted and de-duplicated.
/// @export
#[extendr]
fn ferx_rust_fit_option_keys() -> Vec<String> {
    entry(move || {
        let mut keys: Vec<String> = ferx_core::framework_keys()
            .iter()
            .chain(
                FIT_OPTION_METHODS
                    .iter()
                    .flat_map(|m| ferx_core::method_specific_keys(*m)),
            )
            .chain(FIT_OPTION_DATA_SELECTION_KEYS.iter())
            .map(|k| k.to_string())
            .collect();
        keys.sort();
        keys.dedup();
        Ok(keys)
    })
}

/// The value a `[fit_options]` key leaves in the engine's `FitOptions`, or
/// `None` when the engine does not take `value` for `key`.
///
/// `method` is the one key `apply_fit_option` does not own (ferx-core keeps its
/// list-chain syntax in the block parser), so it is read here as the chain the
/// R `method =` argument builds: `foce`, `[saem, imp]` and `saem, imp` alike.
/// Every other key goes through `apply_fit_option` on a fresh `FitOptions`.
fn fit_option_normalised(key: &str, value: &str) -> Option<String> {
    if key == "method" {
        let inner = value.trim().trim_start_matches('[').trim_end_matches(']');
        let chain: Vec<EstimationMethod> = inner
            .split(',')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(method_from_token)
            .collect::<std::result::Result<_, _>>()
            .ok()?;
        return (!chain.is_empty()).then(|| format!("{chain:?}"));
    }
    let mut opts = ferx_core::FitOptions::default();
    match ferx_core::parser::model_parser::apply_fit_option(&mut opts, key, value) {
        Ok(true) => Some(format!("{opts:?}")),
        Ok(false) | Err(_) => None,
    }
}

/// Whether two values of one `[fit_options]` key mean the same thing to the
/// engine (ferx-r #515), for `.ferx_warn_fit_option_conflicts()`.
///
/// Each value is applied to its own default `FitOptions` and the two results
/// are compared whole, so spellings the engine treats as one (`threads` `auto`
/// / `0`, `gradient` `ad` / `autodiff`, `bloq_method` `drop` / `none`, `1e5` /
/// `100000`) agree without R listing them. `NA` when either value is one the
/// engine refuses, or the key is not a fit option; R then compares the text.
///
/// @param key The `[fit_options]` key, as the model file spells it.
/// @param a,b The two values.
/// @return `TRUE`, `FALSE`, or `NA`.
/// @export
#[extendr]
fn ferx_rust_fit_option_same(key: &str, a: &str, b: &str) -> Rbool {
    entry(move || {
        Ok(
            match (fit_option_normalised(key, a), fit_option_normalised(key, b)) {
                (Some(x), Some(y)) => Rbool::from(x == y),
                _ => Rbool::na(),
            },
        )
    })
}

/// Row / column labels of `fit$cov_matrix` for a model file: the labels
/// `ferx_fit()` names the matrix with ([`cov_matrix_labels`]), for a fit read
/// back from a `.fitrx` bundle, whose wire stores the matrix but not its names
/// (ferx-r #417). `ferx_load_fit()` passes the bundle's own `model.ferx` and
/// the fit's bindings, which lay the model out as it was fitted: a level
/// block's thetas exist only once bound to the fit's levels, so the unbound
/// model would have too few coordinates. A model file that does not hash to
/// `model_hash` is refused, since the labels are placed by position. Empty
/// when the laid-out model does not have `cov_matrix_dim` coordinates; R then
/// leaves the matrix unnamed.
///
/// @param model_path The model file the fit was run on.
/// @param model_hash The fit's `model_hash`; empty skips the check.
/// @param fit_bindings The fit's bindings (`.ferx_fit_binding_args()`).
/// @param cov_matrix_dim Side length of the fit's covariance matrix.
/// @return Character, one label per row; empty on a dimension mismatch.
/// @export
#[extendr]
fn ferx_rust_cov_labels(
    model_path: &str,
    model_hash: &str,
    fit_bindings: List,
    cov_matrix_dim: i32,
) -> Vec<String> {
    entry(move || {
        let src = read_fit_model("ferx_load_fit", model_path, model_hash)?;
        let mut parsed = src.parsed;
        let fitted = fit_bindings_from_r(&fit_bindings)?;
        bind_layout_from_fit(&mut parsed, &src.text, &fitted).map_err(|e| e.to_string())?;
        Ok(cov_matrix_labels(&parsed.model, cov_matrix_dim))
    })
}

/// SHA-256 of a string's UTF-8 bytes, as the lowercase hex digest
/// `model_hash` is written in (`ferx_core::io::hash::sha256_bytes`).
///
/// `ferx_save_fit()` checks `fit$model_text` against `fit$model_hash` with it
/// before writing the text as the bundle's `model.ferx`, and checks the model
/// file the same way when it falls back to copying it (ferx-r #577). Unlike
/// `tools::sha256sum()` it needs no file and no R >= 4.5.
///
/// @param text A single string; the caller passes it through `enc2utf8()`.
/// @return The 64-character hex digest.
/// @export
#[extendr]
fn ferx_rust_sha256_text(text: &str) -> String {
    entry(move || Ok(ferx_core::io::hash::sha256_bytes(text.as_bytes())))
}

/// SHA-256 of a raw vector, as the lowercase hex digest `data_hash` is written
/// in (`ferx_core::io::hash::sha256_bytes`).
///
/// `ferx_save_fit(include_data = TRUE)` reads the data file once and checks
/// those bytes against `fit$data_hash` before writing them as the bundle's
/// `data.csv` (ferx-r #585). The bytes need not be UTF-8.
///
/// @param bytes A raw vector.
/// @return The 64-character hex digest.
/// @export
#[extendr]
fn ferx_rust_sha256_raw(bytes: Raw) -> String {
    entry(move || Ok(ferx_core::io::hash::sha256_bytes(bytes.as_slice())))
}

/// The engine's display label for each `method` token, in order (ferx-r #506):
/// `"vi"` -> `"VI"`, `"importance_sampling"` -> `"IMP"`. Each token is read by
/// ferx-core's `parse_method_token`, the parser a `[fit_options]` `method =`
/// line goes through, so `ferx_fit()` validates its `method` argument against
/// the engine instead of a list of its own. An unknown or removed token
/// (`"agq"`) is an error carrying the engine's message.
///
/// @param tokens Character vector of method tokens.
/// @return Character vector of labels, one per token.
/// @export
#[extendr]
fn ferx_rust_method_token_labels(tokens: Vec<String>) -> Vec<String> {
    entry(move || {
        tokens
            .iter()
            .map(|t| method_from_token(t).map(|m| m.label().to_string()))
            .collect::<std::result::Result<Vec<_>, _>>()
            .map_err(argument_refusal)
    })
}

/// The `~ 0 FIX` placeholders the engine takes out of a model file
/// (ferx-core #3150, #3201, #3381): the eta names, then the kappa names, as
/// ferx-core's `zero_fix_drops` reads them by the parse's own selection
/// (ferx-core #3583). It answers for a file whose later stages fail to parse,
/// which is the file the inspect regex fallback reads (ferx-r #860); it errors
/// only where the engine's block extraction does (an unknown block).
///
/// @param model_path Path to .ferx model file
/// @return Character vector of the names that go.
/// @export
#[extendr]
fn ferx_rust_zero_fix_drops(model_path: &str) -> Vec<String> {
    entry(move || {
        let text = std::fs::read_to_string(model_path)
            .map_err(|e| format!("cannot read `{model_path}`: {e}"))?;
        let d = ferx_core::parser::model_parser::zero_fix_drops(&text)?;
        Ok(d.etas.into_iter().chain(d.kappas).collect())
    })
}

/// The theta blocks `print.ferx_fit` reports as a compact summary instead of one
/// row per coefficient (ferx-r #413): ferx-core's own rule
/// (`compact_theta_blocks`, threshold `THETA_BLOCK_COMPACT_MIN` free
/// coefficients), so R and the engine's console report collapse the same blocks.
///
/// @param theta_names Character vector, the fit's theta names in theta order.
/// @return A list with `block` (name), `from` and `to` (1-based, inclusive
///   positions in `theta_names`), one entry per block to collapse.
/// @export
#[extendr]
fn ferx_rust_compact_theta_blocks(theta_names: Vec<String>) -> List {
    entry(move || {
        let blocks = ferx_core::io::output::compact_theta_blocks(&theta_names);
        let block: Vec<String> = blocks.iter().map(|(b, _)| b.clone()).collect();
        let from: Vec<i32> = blocks.iter().map(|(_, r)| r.start as i32 + 1).collect();
        let to: Vec<i32> = blocks.iter().map(|(_, r)| r.end as i32).collect();
        Ok(list!(block = block, from = from, to = to))
    })
}

/// The theta labels of the `Structural:` line in `print.ferx_fit` and
/// `print(summary(fit))`: each scalar theta by name, and each theta block (a
/// level block or a counted `theta NAME[N]`) **once**, whatever its size, as
/// `NAME[KEY1, KEY2] (n coefficients)` - the keys from its level labels
/// (`PLACEBO[STUDY=1,TIME=0]` gives `STUDY, TIME`) - or `NAME (n
/// coefficients)` when the labels carry no keys (ferx-r #538). The line names
/// the model's declarations, so unlike the THETA table (ferx-core's
/// `compact_theta_blocks`, which keeps a block under `THETA_BLOCK_COMPACT_MIN`
/// coefficients as rows) it never lists a block's cells. A block is recognised
/// by the same rule as `compact_theta_blocks`: a run of `NAME[...]` names
/// (a scalar theta name cannot contain a bracket). `n` counts the block's
/// thetas, the names given: a dependent `sum_to_zero` level is not one. It
/// says nothing about which are FIX - a whole block can be (`(init, lower,
/// upper, FIX)`), so it does not say "free" (#560 review, finding 2). A block
/// in `profiled_blocks` (ferx-core #1065) reads `(n coefficients, profiled)`:
/// its levels were solved for, not searched, and a block under the compact
/// threshold has no THETA BLOCKS line to say so.
///
/// @param theta_names Character, the fit's theta names in order.
/// @param profiled_blocks Character, the fit's `profiled_blocks`; empty for a
///   model without a fit.
/// @return Character, one label per scalar theta or block.
/// @export
#[extendr]
fn ferx_rust_structural_theta_labels(
    theta_names: Vec<String>,
    profiled_blocks: Vec<String>,
) -> Vec<String> {
    entry(move || {
        let block_of = |n: &str| -> Option<(String, String)> {
            n.strip_suffix(']')
                .and_then(|r| r.split_once('['))
                .map(|(b, inner)| (b.to_string(), inner.to_string()))
        };
        let mut out = Vec::new();
        let mut i = 0;
        while i < theta_names.len() {
            let Some((block, first)) = block_of(&theta_names[i]) else {
                out.push(theta_names[i].clone());
                i += 1;
                continue;
            };
            let start = i;
            while i < theta_names.len()
                && block_of(&theta_names[i]).is_some_and(|(b, _)| b == block)
            {
                i += 1;
            }
            let n = i - start;
            let keys: Vec<&str> = first
                .split(',')
                .filter_map(|part| part.split_once('=').map(|(k, _)| k.trim()))
                .collect();
            let noun = if n == 1 { "coefficient" } else { "coefficients" };
            let profiled = if profiled_blocks.contains(&block) {
                ", profiled"
            } else {
                ""
            };
            out.push(if keys.is_empty() {
                format!("{block} ({n} {noun}{profiled})")
            } else {
                format!("{block}[{}] ({n} {noun}{profiled})", keys.join(", "))
            });
        }
        Ok(out)
    })
}

/// A row formatter's scale vector is either empty (a fit from before
/// ferx-core #1643: every row unknown) or one token per row. ferx-core reads a
/// missing token as log-normal, so a short vector would print an additive or
/// logit row's spread as a log-normal CV% (ferx-r #562).
fn check_row_types_len(len: usize, n: usize, field: &str) -> std::result::Result<(), String> {
    if len == 0 || len == n {
        Ok(())
    } else {
        Err(format!("{field} has length {len}, not {n} (one per row) or 0"))
    }
}

/// The `OMEGA_IOV` rows `print.ferx_fit` prints, one `name = variance  (note)
/// SE = ...` line per kappa and a weighted kappa's (ferx-core #1031) weight line
/// under it: ferx-core's own `format_kappa_rows_from` (#1825), the formatter
/// behind the engine's console and `format_summary`, so R cannot drift from
/// them again (ferx-r #470). Takes the fit's own fields at print time, because
/// `ferx_covariance(fit)` changes `covariance_status` after the fit.
///
/// @param omega_iov Numeric, the `n_kappa` x `n_kappa` IOV matrix flattened
///   column-major.
/// @param n_kappa Integer, its dimension.
/// @param kappa_names Character, one name per kappa (shorter reads `KAPPA`).
/// @param kappa_fixed Logical FIX flags, or `NULL`; `NA` reads as not fixed.
/// @param se_kappa Numeric diagonal SEs, or `NULL` for `SE = N/A`.
/// @param kappa_param_types Character scale tokens (`log_normal`, `additive`,
///   `logit`, `logit_probability`, `custom`), one per kappa, or empty for a
///   fit from before ferx-core #1643 (the log-normal CV%); any other length
///   is refused.
/// @param kappa_weights Character weight column per kappa, `NA` for an
///   unweighted one, or `NULL` when no kappa is weighted.
/// @param kappa_weight_typical Numeric typical weight per kappa, `NA` where
///   none, or `NULL`.
/// @param kappa_levels Character level per kappa of a model with nested
///   levels (`K_ST at STUDY`, ferx-core #1082), or empty for every other model.
/// @param covariance_status `"computed"`, `"failed"`, `"not_requested"` or
///   `"sir_fallback"` (any case, underscores optional, as a loaded `.fitrx`
///   spells them).
/// @param ascii Logical: spell the arrow and kappa glyphs in ASCII, for a
///   console that cannot print UTF-8.
/// @return One string, one row per `\n`.
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_kappa_rows(
    omega_iov: Vec<f64>,
    n_kappa: i32,
    kappa_names: Vec<String>,
    kappa_fixed: Robj,
    se_kappa: Robj,
    kappa_param_types: Vec<String>,
    kappa_weights: Robj,
    kappa_weight_typical: Robj,
    kappa_levels: Vec<String>,
    covariance_status: &str,
    ascii: bool,
) -> String {
    entry(move || {
        use ferx_core::io::output::{format_kappa_rows_from, KappaRowsInput, KappaRowsOptions};
        let n = n_kappa.max(0) as usize;
        if omega_iov.len() != n * n {
            return Err(format!(
                "omega_iov has {} values, not {n} x {n}",
                omega_iov.len()
            ));
        }
        let omega_iov = nalgebra::DMatrix::from_column_slice(n, n, &omega_iov);
        let kappa_fixed = flags_from_robj(&kappa_fixed, "kappa_fixed")?;
        let se_kappa: Option<Vec<f64>> = if se_kappa.is_null() {
            None
        } else {
            Some(se_kappa.as_real_vector().ok_or("se_kappa must be numeric")?)
        };
        check_row_types_len(kappa_param_types.len(), n, "kappa_param_types")?;
        let kappa_param_types = kappa_param_types
            .iter()
            .map(|t| eta_param_type_from_str(t))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let kappa_weights: Vec<Option<String>> = if kappa_weights.is_null() {
            Vec::new()
        } else {
            let s: Strings = kappa_weights
                .try_into()
                .map_err(|_| "kappa_weights must be character".to_string())?;
            s.iter()
                .map(|w| (!w.is_na()).then(|| w.to_string()))
                .collect()
        };
        let kappa_weight_typical: Vec<Option<f64>> = if kappa_weight_typical.is_null() {
            Vec::new()
        } else {
            kappa_weight_typical
                .as_real_vector()
                .ok_or("kappa_weight_typical must be numeric")?
                .into_iter()
                .map(|v| (!v.is_nan()).then_some(v))
                .collect()
        };
        let covariance_status = covariance_status_from_str(covariance_status)?;
        let input = KappaRowsInput {
            omega_iov: &omega_iov,
            kappa_names: &kappa_names,
            kappa_fixed: &kappa_fixed,
            se_kappa: se_kappa.as_deref(),
            kappa_param_types: &kappa_param_types,
            kappa_weights: &kappa_weights,
            kappa_weight_typical: &kappa_weight_typical,
            kappa_levels: &kappa_levels,
            covariance_status,
            // ferx-core #1716: R does not yet carry a KAPPA's density (ferx-r #707).
            kappa_distribution_notes: Vec::new(),
        };
        Ok(format_kappa_rows_from(
            &input,
            KappaRowsOptions { ascii, ..Default::default() },
        ))
    })
}

/// The KAPPA rows ferx-core's console prints for a `.fitrx` bundle: core's
/// own loader, then `KappaRowsInput::from_result` on the `FitResult` it
/// builds - the path `print_results` and `format_summary` take, which never
/// passes through R's copy of the fit or [`ferx_rust_kappa_rows`]'s argument
/// conversion. The test oracle for `print.ferx_fit()`'s KAPPA block (#470).
///
/// @param path The bundle to read.
/// @return One string, one row per `\n`; empty when the fit has no IOV.
/// @export
#[extendr]
fn ferx_rust_fitrx_kappa_rows(path: &str) -> String {
    entry(move || {
        use ferx_core::io::output::{format_kappa_rows_from, KappaRowsInput, KappaRowsOptions};
        let loaded = ferx_core::io::fitrx::load_fit(Path::new(path))
            .map_err(|e| format!("ferx-core's .fitrx loader refused `{path}`: {e}"))?;
        Ok(KappaRowsInput::from_result(&loaded.fit).map_or_else(String::new, |input| {
            format_kappa_rows_from(&input, KappaRowsOptions::default())
        }))
    })
}

/// A covariance status as R holds it - `fit$covariance_status`, any case,
/// underscores optional, since a loaded `.fitrx` spells it in CamelCase - read
/// back for the row formatters.
fn covariance_status_from_str(s: &str) -> std::result::Result<CovarianceStatus, String> {
    let key = s.to_ascii_lowercase().replace('_', "");
    all_covariance_statuses()
        .into_iter()
        .find(|c| covariance_status_str(c).replace('_', "") == key)
        .ok_or_else(|| format!("unknown covariance_status {key:?}"))
}

/// The R spelling of a `CovarianceStatus`, as `fit$covariance_status` holds
/// it. `SirFallback`: the covariance Hessian was non-PD and
/// `covariance_fallback = sir` produced SIR-based intervals (ferx-core #245);
/// the R side maps it to the "SirFallback" label (see persist.R).
fn covariance_status_str(c: &CovarianceStatus) -> &'static str {
    match c {
        CovarianceStatus::Computed => "computed",
        CovarianceStatus::Failed => "failed",
        CovarianceStatus::NotRequested => "not_requested",
        CovarianceStatus::SirFallback => "sir_fallback",
    }
}

/// Every `CovarianceStatus`. The match is exhaustive, so a variant ferx-core
/// adds fails to compile here until it is listed (and spelled in
/// [`covariance_status_str`]).
fn all_covariance_statuses() -> Vec<CovarianceStatus> {
    use CovarianceStatus as C;
    let listed = |c: &C| match c {
        C::Computed | C::Failed | C::NotRequested | C::SirFallback => (),
    };
    let all = vec![C::Computed, C::Failed, C::NotRequested, C::SirFallback];
    all.iter().for_each(listed);
    all
}

/// The `fit$covariance_status` spellings the row formatters' glue reads
/// ([`ferx_rust_kappa_rows`], [`ferx_rust_omega_rows`]), one per ferx-core
/// `CovarianceStatus`, so R's pre-check of the field never hand-copies the
/// list (#551). The glue also accepts any case and drops underscores.
///
/// @return Character vector, snake_case.
/// @export
#[extendr]
fn ferx_rust_known_covariance_statuses() -> Vec<String> {
    entry(move || {
        Ok(all_covariance_statuses()
            .into_iter()
            .map(|c| covariance_status_str(&c).to_string())
            .collect())
    })
}

/// A logical R vector or `NULL` as per-entry flags; `NULL` gives an empty
/// vector (every entry false) and `NA` reads as false.
fn flags_from_robj(x: &Robj, what: &str) -> std::result::Result<Vec<bool>, String> {
    if x.is_null() {
        return Ok(Vec::new());
    }
    Ok(x.as_logical_slice()
        .ok_or_else(|| format!("{what} must be logical"))?
        .iter()
        .map(|b| b.is_true())
        .collect())
}

/// A character R vector or `NULL` as per-entry optional strings; `NULL` gives
/// an empty vector, and `NA` or `""` reads as `None`.
fn opt_strings_from_robj(x: Robj, what: &str) -> std::result::Result<Vec<Option<String>>, String> {
    if x.is_null() {
        return Ok(Vec::new());
    }
    let s: Strings = x.try_into().map_err(|_| format!("{what} must be character"))?;
    Ok(s.iter()
        .map(|v| (!v.is_na() && !v.is_empty()).then(|| v.to_string()))
        .collect())
}

/// The options `print.ferx_fit()` renders its OMEGA rows with: the scale tag,
/// an additive ETA's CV% and a logit ETA's +/-1 SD at the linked theta, and
/// `[initial specified as SD]` - the extras R's own loop printed before #543.
/// [`ferx_rust_omega_rows`] and its oracle [`ferx_rust_fitrx_omega_rows`] both
/// read this, so the two differ only in where the fields come from.
fn r_print_omega_rows_options() -> ferx_core::io::output::OmegaRowsOptions {
    ferx_core::io::output::OmegaRowsOptions {
        type_tag: true,
        typical_value_spread: true,
        init_as_sd: true,
        ..Default::default()
    }
}

/// The OMEGA rows `print.ferx_fit` prints, one `name [tag] = variance  (note)
/// SE = ...` line per ETA: ferx-core's own `format_omega_rows_from` (#1859),
/// the formatter behind the engine's console and `format_summary`, so R's
/// OMEGA rows cannot drift from them, nor from the KAPPA rows under them
/// (ferx-r #543). Takes the fit's own fields at print time, because
/// `ferx_covariance(fit)` changes `covariance_status` after the fit.
/// Off-diagonal correlations are not part of the rows.
///
/// @param omega Numeric, the `n_eta` x `n_eta` matrix flattened column-major.
/// @param n_eta Integer, its dimension.
/// @param eta_names Character, one label per ETA.
/// @param omega_fixed Logical FIX flags, or `NULL`; `NA` reads as not fixed.
/// @param se_omega Numeric SEs - one per ETA, or the packed lower triangle of
///   a block omega - or `NULL` for `SE = N/A`.
/// @param eta_param_types Character scale token per ETA (`log_normal`,
///   `additive`, `logit`, `logit_probability`, `custom`), `NA` for unknown;
///   empty when the fit carries none (the log-normal CV%, no tag); any other
///   length than `n_eta` is refused.
/// @param omega_init_as_sd Logical SD-init flags, or `NULL`.
/// @param linked_theta_names Character, each ETA's linked theta, `NA` or `""`
///   for none; or empty.
/// @param linked_theta_values Numeric, that theta's estimate, parallel; `NA`
///   for none.
/// @param linked_theta_transforms Character, that theta's transform
///   (`identity`, `log`, `logit`, `logit_probability`), `NA` when unknown.
/// @param covariance_status As for `ferx_rust_kappa_rows`.
/// @return One string, one row per `\n`; empty when `n_eta` is 0.
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_omega_rows(
    omega: Vec<f64>,
    n_eta: i32,
    eta_names: Vec<String>,
    omega_fixed: Robj,
    se_omega: Robj,
    eta_param_types: Robj,
    omega_init_as_sd: Robj,
    linked_theta_names: Robj,
    linked_theta_values: Robj,
    linked_theta_transforms: Robj,
    covariance_status: &str,
) -> String {
    entry(move || {
        use ferx_core::io::output::{format_omega_rows_from, EtaLinkedTheta, OmegaRowsInput};
        let n = n_eta.max(0) as usize;
        if omega.len() != n * n {
            return Err(format!("omega has {} values, not {n} x {n}", omega.len()));
        }
        let omega = nalgebra::DMatrix::from_column_slice(n, n, &omega);
        let omega_fixed = flags_from_robj(&omega_fixed, "omega_fixed")?;
        let omega_init_as_sd = flags_from_robj(&omega_init_as_sd, "omega_init_as_sd")?;
        let se_omega: Option<Vec<f64>> = if se_omega.is_null() {
            None
        } else {
            Some(se_omega.as_real_vector().ok_or("se_omega must be numeric")?)
        };
        let eta_param_types = opt_strings_from_robj(eta_param_types, "eta_param_types")?;
        check_row_types_len(eta_param_types.len(), n, "eta_param_types")?;
        let eta_param_types = eta_param_types
            .into_iter()
            .map(|t| t.map(|t| eta_param_type_from_str(&t)).transpose())
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let theta_names = opt_strings_from_robj(linked_theta_names, "linked_theta_names")?;
        let theta_values: Vec<f64> = if linked_theta_values.is_null() {
            Vec::new()
        } else {
            linked_theta_values
                .as_real_vector()
                .ok_or("linked_theta_values must be numeric")?
        };
        let theta_transforms =
            opt_strings_from_robj(linked_theta_transforms, "linked_theta_transforms")?
                .into_iter()
                .map(|t| t.map(|t| theta_transform_from_str(&t)).transpose())
                .collect::<std::result::Result<Vec<_>, _>>()?;
        let eta_linked_thetas: Vec<Option<EtaLinkedTheta>> = theta_names
            .into_iter()
            .enumerate()
            .map(|(i, name)| {
                let value = theta_values.get(i).copied().filter(|v| !v.is_nan())?;
                Some(EtaLinkedTheta {
                    name: name?,
                    value,
                    transform: theta_transforms.get(i).copied().flatten(),
                })
            })
            .collect();
        let input = OmegaRowsInput {
            omega: &omega,
            eta_names: &eta_names,
            omega_fixed: &omega_fixed,
            se_omega: se_omega.as_deref(),
            eta_param_types,
            omega_init_as_sd: &omega_init_as_sd,
            eta_linked_thetas,
            covariance_status: covariance_status_from_str(covariance_status)?,
            // ferx-core #1716: R does not yet carry an ETA's density (ferx-r #707).
            eta_distribution_notes: Vec::new(),
        };
        Ok(format_omega_rows_from(&input, r_print_omega_rows_options()))
    })
}

/// One SIGMA row of `print.ferx_fit()`, newline included: ferx-core's own
/// `format_sigma_row` (#3236), so the CV% - `sigma * 100` for a proportional
/// sigma, the exact log-normal one for an SD on the log scale under
/// log-transform-both-sides - is the engine's, not an R copy. The options are
/// the ones that reproduce R's former `.ferx_sigma_row()` layout byte for byte
/// (core's `sigma_row_reproduces_ferx_r_layout`).
///
/// @param name The label; ` [FIX]` is appended when `fixed`.
/// @param value Sigma, on the SD scale.
/// @param sigma_type `"proportional"`, `"additive"`, or `NA` / any other
///   string for unknown (no CV%, no type tag).
/// @param log_scale `TRUE` for an SD on the log scale (`fit$sigma_log_scale`).
/// @param magnitude `TRUE` for a sigma scaled per observation
///   (`fit$sigma_magnitude`, ferx-core #3251): no CV%.
/// @param fixed Fixed by the model: `SE = ---`.
/// @param se The SE; `NA` or `NULL` prints `N/A`.
/// @param init_as_sd Declared `(sd)`: `[initial specified as SD]`.
/// @param name_width The name's pad: 16 for a base sigma, 20 for an override.
/// @return One string.
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_sigma_row(
    name: &str,
    value: f64,
    sigma_type: Robj,
    log_scale: bool,
    magnitude: bool,
    fixed: bool,
    se: Robj,
    init_as_sd: bool,
    name_width: i32,
) -> String {
    entry(move || {
        use ferx_core::io::output::{format_sigma_row, SigmaRow, SigmaRowsOptions};
        let sigma_type = match opt_strings_from_robj(sigma_type, "sigma_type")?
            .first()
            .cloned()
            .flatten()
            .as_deref()
        {
            Some("proportional") => Some(SigmaType::Proportional),
            Some("additive") => Some(SigmaType::Additive),
            _ => None,
        };
        let row = SigmaRow {
            name,
            value,
            sigma_type,
            log_scale,
            magnitude,
            fixed,
            se: if se.is_null() { None } else { se.as_real().filter(|v| !v.is_nan()) },
            init_as_sd,
        };
        Ok(format_sigma_row(
            &row,
            SigmaRowsOptions {
                type_tag: true,
                variance: true,
                additive_sd: true,
                init_as_sd: true,
                name_width: name_width.max(0) as usize,
                ..Default::default()
            },
        ))
    })
}

/// The OMEGA rows ferx-core prints for a `.fitrx` bundle with
/// `print.ferx_fit()`'s options: core's own loader, then
/// `OmegaRowsInput::from_result` on the `FitResult` it builds, which never
/// passes through R's copy of the fit or [`ferx_rust_omega_rows`]'s argument
/// conversion. The test oracle for `print.ferx_fit()`'s OMEGA block (#543).
///
/// @param path The bundle to read.
/// @return One string, one row per `\n`; empty when the fit has no ETAs.
/// @export
#[extendr]
fn ferx_rust_fitrx_omega_rows(path: &str) -> String {
    entry(move || {
        use ferx_core::io::output::{format_omega_rows_from, OmegaRowsInput};
        let loaded = ferx_core::io::fitrx::load_fit(Path::new(path))
            .map_err(|e| format!("ferx-core's .fitrx loader refused `{path}`: {e}"))?;
        Ok(format_omega_rows_from(
            &OmegaRowsInput::from_result(&loaded.fit),
            r_print_omega_rows_options(),
        ))
    })
}

/// The off-diagonal entries of a random-effect covariance matrix that
/// `print.ferx_fit()`'s `--- Correlations ---` blocks report, under the OMEGA
/// rows and under a `block_kappa`'s KAPPA rows: ferx-core's own
/// `offdiag_corrs` (#2231), the walk behind the engine's console and
/// `format_summary`. Core owns which pairs are reported (`|cov| > 1e-15`, in
/// row-major lower-triangle order) and each one's correlation (the
/// `param_corr` entry, else cov over sqrt(var_i * var_j), 0 when a variance is
/// not positive); R formats each line with its own label convention (ferx-r
/// #547).
///
/// @param m Numeric, the `n` x `n` matrix flattened column-major.
/// @param n Integer, its dimension.
/// @param param_corr The parameter-correlation matrix
///   (`fit$omega_param_corr` / `fit$omega_iov_param_corr`), or `NULL`.
/// @return A list of parallel vectors, one element per reported pair: `i`,
///   `j` (1-based, `j < i`), `cov`, `corr`, and `param_corr` (`TRUE` when
///   `corr` is the `param_corr` entry, `FALSE` for the fallback).
/// @export
#[extendr]
fn ferx_rust_offdiag_corrs(m: Vec<f64>, n: i32, param_corr: Robj) -> List {
    entry(move || {
        use ferx_core::io::output::{offdiag_corrs, OffDiagCorrSource};
        let n = n.max(0) as usize;
        if m.len() != n * n {
            return Err(format!("m has {} values, not {n} x {n}", m.len()));
        }
        let m = nalgebra::DMatrix::from_column_slice(n, n, &m);
        let param_corr = if param_corr.is_null() {
            None
        } else {
            let values = param_corr
                .as_real_vector()
                .ok_or("param_corr must be a numeric matrix")?;
            let dim = param_corr
                .get_attrib("dim")
                .and_then(|d| d.as_integer_vector());
            let (nr, nc) = match dim.as_deref() {
                Some(&[nr, nc]) if nr >= 0 && nc >= 0 => (nr as usize, nc as usize),
                _ => return Err("param_corr must be a numeric matrix".to_string()),
            };
            if values.len() != nr * nc {
                return Err(format!("param_corr has {} values, not {nr} x {nc}", values.len()));
            }
            Some(nalgebra::DMatrix::from_column_slice(nr, nc, &values))
        };
        let corrs = offdiag_corrs(&m, param_corr.as_ref(), &[], "");
        Ok(list!(
            i = corrs.iter().map(|c| c.i as i32 + 1).collect::<Vec<_>>(),
            j = corrs.iter().map(|c| c.j as i32 + 1).collect::<Vec<_>>(),
            cov = corrs.iter().map(|c| c.cov).collect::<Vec<_>>(),
            corr = corrs.iter().map(|c| c.corr).collect::<Vec<_>>(),
            param_corr = corrs
                .iter()
                .map(|c| c.corr_source == OffDiagCorrSource::ParamCorr)
                .collect::<Vec<_>>()
        ))
    })
}

/// `.fitrx` `warning_details` entries (ferx-core #2268) read back through
/// ferx-core's own `WarningEntry`, and written again in serde's spelling: the
/// string `fit_result_to_list` gave the live fit, so a reloaded fit's
/// `fit$warning_details` is `identical()` to the one it was saved from (jsonlite
/// and serde spell numbers differently). An entry the engine cannot read - a
/// `category` this ferx does not know, written by a newer ferx-core - is
/// dropped, as ferx-core's loader drops it; its message stays in
/// `fit$warnings`.
///
/// @param entries Character vector, one JSON object per entry.
/// @return Character vector of the entries kept, in order.
/// @export
#[extendr]
fn ferx_rust_warning_details_canonical(entries: Vec<String>) -> Vec<String> {
    entry(move || {
        Ok(entries
            .iter()
            .filter_map(|e| serde_json::from_str::<ferx_core::WarningEntry>(e).ok())
            .filter(|e| e.details.is_some())
            .filter_map(|e| serde_json::to_string(&e).ok())
            .collect())
    })
}

/// `c(min, median, max)` of a compact theta block's coefficients, as
/// `print.ferx_fit()`'s THETA BLOCKS lines report them: ferx-core's own
/// `block_summary` (#1812), the one behind the engine's console report,
/// `format_summary` and fit YAML (median = lower middle value on an even
/// count; NaN ordered by `total_cmp`; all NaN for an empty block).
///
/// @param values Numeric, the block's coefficients.
/// @return Numeric of length 3.
/// @export
#[extendr]
fn ferx_rust_block_summary(values: Vec<f64>) -> Vec<f64> {
    entry(move || {
        let (min, median, max) = ferx_core::io::output::block_summary(&values);
        Ok(vec![min, median, max])
    })
}

/// A theta transform as R spells it (`fit$theta_transforms`) read back.
fn theta_transform_from_str(s: &str) -> std::result::Result<ThetaTransform, String> {
    match s {
        "identity" => Ok(ThetaTransform::Identity),
        "log" => Ok(ThetaTransform::Log),
        "logit" => Ok(ThetaTransform::Logit),
        "logit_probability" => Ok(ThetaTransform::LogitProbability),
        other => Err(format!("unknown theta transform {other:?}")),
    }
}

/// [`eta_param_type_str`] read back.
fn eta_param_type_from_str(
    s: &str,
) -> std::result::Result<ferx_core::types::EtaParamType, String> {
    all_eta_param_types()
        .into_iter()
        .find(|&t| eta_param_type_str(t) == s)
        .ok_or_else(|| format!("unknown random-effect scale {s:?}"))
}

/// Every `EtaParamType`. The match is exhaustive, so a variant ferx-core adds
/// fails to compile here until it is listed (and spelled in
/// [`eta_param_type_str`]).
fn all_eta_param_types() -> Vec<ferx_core::types::EtaParamType> {
    use ferx_core::types::EtaParamType as T;
    let listed = |t: T| match t {
        T::LogNormal | T::Additive | T::Logit | T::LogitProbability | T::Custom => (),
    };
    let all = vec![T::LogNormal, T::Additive, T::Logit, T::LogitProbability, T::Custom];
    all.iter().copied().for_each(listed);
    all
}

/// The random-effect scale spellings the glue reads back
/// (`eta_param_types`, `kappa_param_types`), one per ferx-core
/// `EtaParamType`, so R's pre-check of those fields never hand-copies the
/// list (#551).
///
/// @return Character vector.
/// @export
#[extendr]
fn ferx_rust_known_eta_param_types() -> Vec<String> {
    entry(move || {
        Ok(all_eta_param_types()
            .into_iter()
            .map(|t| eta_param_type_str(t).to_string())
            .collect())
    })
}

/// The R spelling of an `EtaParamType`, as `eta_param_types`,
/// `kappa_param_types` and the `.fitrx` wire use it.
fn eta_param_type_str(t: ferx_core::types::EtaParamType) -> &'static str {
    match t {
        ferx_core::types::EtaParamType::LogNormal        => "log_normal",
        ferx_core::types::EtaParamType::Additive         => "additive",
        ferx_core::types::EtaParamType::Logit            => "logit",
        ferx_core::types::EtaParamType::LogitProbability => "logit_probability",
        ferx_core::types::EtaParamType::Custom           => "custom",
    }
}

/// Each ETA's scale and linked theta, looked up **by name** in the engine's
/// `eta_param_info` (given as three parallel vectors) (#438). That list is in
/// [individual_parameters] statement order, not `eta_names` order: it skips an
/// ETA no statement classifies and holds one entry per parameter an ETA
/// enters. Entries that all agree give that type (that theta); a disagreement
/// gives `"custom"` (no theta); no entry gives `None`, NA in R (no theta):
/// the scale is unknown, as ferx-core's own `eta_type()` says, and the
/// console prints that row's log-normal CV% with no tag (#447). An empty
/// list gives empty vectors, the same "unknown" for every ETA.
fn eta_info_by_name(
    eta_names: &[String],
    info_names: &[String],
    info_types: &[String],
    info_linked: &[String],
) -> (Vec<Option<String>>, Vec<String>) {
    if info_names.is_empty() {
        return (Vec::new(), Vec::new());
    }
    eta_names
        .iter()
        .map(|name| {
            let mut hits = (0..info_names.len()).filter(|&k| &info_names[k] == name);
            let Some(first) = hits.next() else {
                return (None, String::new());
            };
            let (mut ty, mut linked) = (info_types[first].clone(), info_linked[first].clone());
            for k in hits {
                if info_types[k] != info_types[first] {
                    ty = "custom".to_string();
                }
                if info_linked[k] != info_linked[first] {
                    linked = String::new();
                }
            }
            (Some(ty), linked)
        })
        .unzip()
}

/// Map a `.fitrx` bundle's `eta_param_info` onto its ETAs by name.
///
/// `ferx_load_fit()` reads `eta_param_info` from the bundle, where ferx-core
/// writes it in statement order; this applies the same by-name rule as a live
/// fit (#438), so a loaded fit and a fresh one cannot disagree.
///
/// @param eta_names Character vector, the fit's ETA names.
/// @param info_names,info_types,info_linked Parallel character vectors, one
///   element per `eta_param_info` entry (`""` for no linked theta).
/// @return List with `eta_param_types` (NA for an ETA with no entry) and
///   `eta_linked_theta`, parallel to `eta_names`, or both empty when
///   `info_names` is.
/// @export
#[extendr]
fn ferx_rust_eta_info_by_name(
    eta_names: Vec<String>,
    info_names: Vec<String>,
    info_types: Vec<String>,
    info_linked: Vec<String>,
) -> List {
    entry(move || {
        if info_types.len() != info_names.len() || info_linked.len() != info_names.len() {
            return Err(format!(
                "eta_param_info vectors differ in length: {} names, {} types, {} linked thetas",
                info_names.len(),
                info_types.len(),
                info_linked.len()
            ));
        }
        let (types, linked) = eta_info_by_name(&eta_names, &info_names, &info_types, &info_linked);
        Ok(list!(eta_param_types = types, eta_linked_theta = linked))
    })
}

/// Classify flat warning messages with the engine's own classifier.
///
/// No fit reads this: a fresh fit and a loaded one both carry the engine's
/// `warnings_structured` (ferx-r #760). The tests use it to pin each guidance
/// arm in `.ferx_warning_guidance()` to the category
/// `ferx_core::classify_warning` gives its message, without keeping a second
/// copy of the engine's message patterns. A leading `[METHOD]` chain prefix is
/// split off into `source_method`, as on a fresh fit.
///
/// @param messages Character vector of warning messages.
/// @return A list of four parallel character vectors: `severity` (lowercase),
///   `category` (the `WarningCode` token), `message` and `source_method`.
/// @export
#[extendr]
fn ferx_rust_classify_warnings(messages: Vec<String>) -> List {
    entry(move || {
        let entries: Vec<_> = messages
            .iter()
            .map(|m| ferx_core::classify_warning(m))
            .collect();
        let severity: Vec<String> = entries
            .iter()
            .map(|w| format!("{:?}", w.severity).to_lowercase())
            .collect();
        let category: Vec<String> = entries
            .iter()
            .map(|w| w.category.as_str().to_string())
            .collect();
        let message: Vec<String> = entries.iter().map(|w| w.message.clone()).collect();
        let source_method: Vec<String> = entries
            .iter()
            .map(|w| w.source_method.clone().unwrap_or_default())
            .collect();
        Ok(list!(
            severity = severity,
            category = category,
            message = message,
            source_method = source_method
        ))
    })
}

/// Validate a .ferx model file (and optionally its dataset) without fitting.
///
/// Runs the parser plus every data-independent check, and — when `data_path`
/// is non-empty — the data-dependent checks too (covariates, per-CMT
/// scaling/error-model, steady-state, lagtime). Returns the full
/// `CheckReport` flattened to R-friendly parallel vectors.
///
/// @param model_path Path to .ferx model file
/// @param data_path  Path to NONMEM CSV, or `""` to skip data-dependent checks
/// @return Named list with
///   * `ok` (logical) — true when no error-severity diagnostics
///   * `model` (chr) — model file stem
///   * `data` (chr) — data path used, or `""`
///   * `severity` / `code` / `message` / `block` / `line` / `suggestion`
///     — parallel vectors, one entry per diagnostic; `severity` is
///     `"error"`, `"warning"` or `"info"`
/// @export
#[extendr]
fn ferx_rust_validate_model(model_path: &str, data_path: &str) -> List {
    entry(move || {
        let data_opt: Option<&str> = if data_path.is_empty() { None } else { Some(data_path) };
        let report = ferx_core::validate_model_file(model_path, data_opt);

        let n = report.diagnostics.len();
        let mut severity: Vec<String> = Vec::with_capacity(n);
        let mut code:     Vec<String> = Vec::with_capacity(n);
        let mut message:  Vec<String> = Vec::with_capacity(n);
        let mut block:    Vec<String> = Vec::with_capacity(n);
        let mut line:     Vec<i32>    = Vec::with_capacity(n);
        let mut suggestion: Vec<String> = Vec::with_capacity(n);
        for d in &report.diagnostics {
            // Lowercased variant name, as `ferx_rust_classify_warnings()` does,
            // rather than an exhaustive match: ferx-core #2427 added
            // `Severity::Info`, and a match over the variants this crate knew
            // stopped compiling against it (ferx-r #660). The R side reads
            // "error", "warning" and "info".
            severity.push(format!("{:?}", d.severity).to_lowercase());
            code.push(d.code.clone());
            message.push(d.message.clone());
            block.push(d.block.clone().unwrap_or_default());
            // 0 sentinel for "no line" — R side maps to NA_integer_.
            line.push(d.line.map(|l| l as i32).unwrap_or(0));
            suggestion.push(d.suggestion.clone().unwrap_or_default());
        }

        Ok(list!(
            ok = report.valid,
            model = report.model,
            data = report.data.unwrap_or_default(),
            severity = severity,
            code = code,
            message = message,
            block = block,
            line = line,
            suggestion = suggestion,
        ))
    })
}

/// Return the dataset path declared in a model file's `[data]` block (#254).
///
/// Parses `model_path` and returns the `[data] path = ...` value, already
/// resolved relative to the model file's directory (ferx-core #690). Returns
/// `""` when the model declares no `[data]` block, so the R side can map the
/// empty string to `NULL`.
///
/// @param model_path Path to .ferx model file
/// @return Character scalar: the resolved data path, or `""` if none declared
/// @export
#[extendr]
fn ferx_rust_model_data_path(model_path: &str) -> String {
    entry(move || {
        Ok(match ferx_core::parser::model_parser::parse_full_model_file(Path::new(model_path)) {
            Ok(p) => p.data_path.unwrap_or_default(),
            Err(e) => return Err(format!("Error parsing model: {e}")),
        })
    })
}

/// Return the column remappings a model file's `[data]` block declares (#730).
///
/// Parses `model_path` and returns `parsed.column_map` as two parallel
/// character vectors: `target` (the name the engine's reader gives the column:
/// a canonical role upper-cased, e.g. `"TIME"`, or an arbitrary rename such as
/// `WT` kept as written, #742) and `actual` (the CSV header renamed to it,
/// matched case-insensitively, e.g. `"TAFD"`). Both are empty when the model
/// declares no mappings. The R helpers that re-read the raw
/// CSV (`ferx_apply_selection()`, `fit$eta_cov`) apply these renames so they
/// see the columns the engine's reader sees (ferx-r #405 review).
///
/// @param model_path Path to .ferx model file
/// @return Named list with character vectors `target` and `actual`
/// @export
#[extendr]
fn ferx_rust_model_column_map(model_path: &str) -> List {
    entry(move || {
        let parsed =
            match ferx_core::parser::model_parser::parse_full_model_file(Path::new(model_path)) {
                Ok(p) => p,
                Err(e) => return Err(format!("Error parsing model: {e}")),
            };
        let (target, actual): (Vec<String>, Vec<String>) =
            parsed.column_map.iter().cloned().unzip();
        Ok(list!(target = target, actual = actual))
    })
}

/// A model file's `[data_selection]` clauses in the spelling the reader reports
/// them: `ignore` / `accept` as `FilterClause::source` (the `fit$exclusions`
/// label minus its `ignore: ` / `accept: ` prefix), `ignore_subjects` bare as
/// stored. The raw `ignore_exprs` text is not that spelling: a quoted block
/// value (`ignore = "DV < 1.0"`) keeps its quotes there (ferx-r #794). The
/// parser has already validated every clause, so none is dropped here.
fn data_selection_sources(
    opts: &FitOptions,
) -> (Vec<String>, Vec<String>, Vec<String>) {
    let sources = |exprs: &[String]| -> Vec<String> {
        exprs
            .iter()
            .filter_map(|e| ferx_core::io::filter_expr::FilterClause::parse(e).ok())
            .map(|c| c.source)
            .collect()
    };
    (sources(&opts.ignore_exprs), sources(&opts.accept_exprs), opts.ignore_subjects.clone())
}

/// Return the selection a model file's `[data_selection]` block states (#794).
///
/// Parses `model_path` and returns the block's clauses as the engine's reader
/// applies and reports them, so `ferx_apply_selection(model = )` previews the
/// records `ferx_fit()` keeps and `ferx_fit()` can tell a `ferx_data`'s own
/// copy of the model's clauses from call-time ones.
///
/// @param model_path Path to .ferx model file
/// @return Named list with character vectors `ignore`, `accept` and
///   `ignore_subjects`, each empty when the block states none
/// @export
#[extendr]
fn ferx_rust_model_data_selection(model_path: &str) -> List {
    entry(move || {
        let parsed =
            match ferx_core::parser::model_parser::parse_full_model_file(Path::new(model_path)) {
                Ok(p) => p,
                Err(e) => return Err(format!("Error parsing model: {e}")),
            };
        let (ignore, accept, ignore_subjects) = data_selection_sources(&parsed.fit_options);
        Ok(list!(ignore = ignore, accept = accept, ignore_subjects = ignore_subjects))
    })
}

/// Which header each user-written name reads, by ferx-core's one column rule
/// (`columns::column_match`, #3474/#3530): the header spelt as written, else the
/// single header the name is the all-upper- or all-lower-case spelling of. The
/// R helpers that re-read a dataset (`[data]` map, `[data_selection]` preview)
/// call this so they read the column the engine's reader reads (ferx-r #851).
///
/// @param headers The dataset's header names.
/// @param reads The names to resolve.
/// @param heads One per `reads`: how an ambiguity error names the read, as the
///   engine's reader names it.
/// @param code The error code an ambiguous read is refused with
///   (`E_DATA_AMBIGUOUS_COLUMN`, `E_FILTER_AMBIGUOUS_COLUMN`).
/// @return Integer vector, one per `reads`: the 1-based header index, `NA`
///   when no header matches. Two or more headers matched by case alone, none
///   as written, is an error.
/// @export
#[extendr]
fn ferx_rust_column_match(
    headers: Vec<String>, reads: Vec<String>, heads: Vec<String>, code: &str,
) -> Integers {
    entry(move || {
        use ferx_core::columns::{ambiguous_column_message, column_match, ColumnMatch};
        if heads.len() != reads.len() {
            return Err("internal: `heads` must have one entry per `reads`".to_string());
        }
        let idx = reads
            .iter()
            .zip(&heads)
            .map(|(read, head)| {
                match column_match(headers.iter().map(String::as_str).zip(1..), read) {
                    ColumnMatch::One(i) => Ok(Rint::from(i)),
                    ColumnMatch::None => Ok(Rint::na()),
                    ColumnMatch::Ambiguous(names) => Err(format!(
                        "{code}: {}.",
                        ambiguous_column_message(head, "data columns", &names)
                    )),
                }
            })
            .collect::<Result<Vec<_>, String>>()?;
        Ok(Integers::from_values(idx))
    })
}

/// Which header reads a record column (`ID`, `TIME`, `EVID`, ...), by
/// ferx-core's one record-column rule (`columns::record_column`, #3529): one
/// header of any casing reads; two or more headers spelling the role in
/// different cases (`TIME,time`) are refused with
/// `E_DATA_AMBIGUOUS_RECORD_COLUMN`, as the engine's reader refuses them. The
/// `[data_selection]` preview reads its role columns through this, so it reads
/// the column the fit reads and refuses what the fit refuses (ferx-r #852).
///
/// @param headers The dataset's header names, after the `[data]` map.
/// @param role The record column, any case.
/// @return The 1-based header index, or `NA` when no header reads it.
/// @export
#[extendr]
fn ferx_rust_record_column(headers: Vec<String>, role: &str) -> Rint {
    entry(move || {
        let idx = ferx_core::columns::record_column(&headers, &role.to_ascii_uppercase())?;
        Ok(idx.map_or(Rint::na(), |i| Rint::from(i as i32 + 1)))
    })
}

/// Return a model file's structure as the engine parses it, before any fit.
///
/// Parses `model_path` and returns `model_structure_list()`, the list a fit
/// carries as `model_structure`, so `ferx_model_inspect()` reports the labels
/// the fit will (ferx-r #573 review). The residual label in particular names
/// a `correlation` line only when the engine keeps it.
///
/// @param model_path Path to .ferx model file
/// @return Named list: `theta_names`, `model_type`, `iiv`, `iov`,
///   `iov_weights`, `residual`
/// @export
#[extendr]
fn ferx_rust_model_structure(model_path: &str) -> Robj {
    entry(move || {
        match ferx_core::parser::model_parser::parse_full_model_file(Path::new(model_path)) {
            Ok(p) => Ok(model_structure_list(&p.model)),
            Err(e) => Err(format!("Error parsing model: {e}")),
        }
    })
}

/// Return a model file's per-CMT endpoints and their kinds.
///
/// `ferx_vpc()` routes on the kind: a binary and a count endpoint share the
/// sdtab's discrete rows, and only the model says which is which (#865).
///
/// @param model_path Path to .ferx model file
/// @return Named list: `cmt` (integer) and `kind` (character: `gaussian`,
///   `tte`, `rtte`, `binary`, `count`, `ctmm` or `dtmm`), one element per
///   declared endpoint in CMT order; both empty for a model with one implicit
///   Gaussian endpoint.
/// @export
#[extendr]
fn ferx_rust_model_endpoints(model_path: &str) -> Robj {
    entry(move || {
        match ferx_core::parser::model_parser::parse_full_model_file(Path::new(model_path)) {
            Ok(p) => {
                let (cmt, kind) = model_endpoint_kinds(&p.model);
                Ok(list!(cmt = cmt, kind = kind).into())
            }
            Err(e) => Err(format!("Error parsing model: {e}")),
        }
    })
}

/// Derive NCA-based starting values from the data without running a fit.
///
/// @param model_path Path to .ferx model file
/// @param data_path Path to NONMEM-format CSV
/// @param method One of "nca", "nca_sweep", "nca_ebe"
/// @return Named list with `theta_names`, `theta`, `theta_fixed`, `eta_names`,
///   `omega` (row-major flattened matrix), `omega_dim`, `method`, and
///   `warnings`. A parse/read error is raised as an R error.
/// @export
#[extendr]
fn ferx_rust_inits_from_nca(model_path: &str, data_path: &str, method: &str) -> List {
    entry(move || {
        let parsed = match ferx_core::parser::model_parser::parse_full_model_file(Path::new(model_path))
        {
            Ok(p) => p,
            Err(e) => return Err(format!("Error parsing model: {e}")),
        };

        let iov_col = parsed.fit_options.iov_column.clone();

        // Read through the same reader as ferx_fit() and the engine's validation
        // pass: it applies the `[data]` column map (a renamed TIME/DV/AMT/...),
        // `[covariates]` and TTE routing. The bare `read_nonmem_csv` used before
        // never saw the column map, so a mapped model failed here with "Missing
        // TIME column" while ferx_predict()/ferx_fit() read it fine (ferx-r #391).
        // The model file's `[data_selection]` is applied too, so the NCA runs on
        // the rows a fit with `inits_from_nca` would see.
        let selection = model_file_selection(&parsed)?;

        let (population, _) = match ferx_core::api::read_population_for(
            &parsed.model,
            &parsed.covariate_decls,
            data_path,
            None,
            iov_col.as_deref(),
            selection.as_ref(),
            &parsed.column_map,
        ) {
            Ok(r) => r,
            Err(e) => return Err(format!("Error reading data: {e}")),
        };

        let nca_method = match method.trim().to_lowercase().as_str() {
            "nca" => ferx_core::NcaInit::Nca,
            "" | "true" | "sweep" | "nca_sweep" => ferx_core::NcaInit::Sweep,
            "ebe" | "nca_ebe" => ferx_core::NcaInit::Ebe,
            other => return Err(format!(
                "Unknown inits_from_nca method '{other}' — expected 'nca', 'nca_sweep', or 'nca_ebe'"
            )),
        };
        let method_label = match nca_method {
            ferx_core::NcaInit::Nca => "nca",
            ferx_core::NcaInit::Sweep => "nca_sweep",
            ferx_core::NcaInit::Ebe => "nca_ebe",
        };

        let suggested = ferx_core::inits_from_nca(&parsed.model, &population, nca_method)
            .map_err(|e| engine_refusal("inits_from_nca: ", e))?;
        let params = &suggested.params;

        // Omega as a row-major flattened matrix (same convention as fit_result_to_list).
        let n_eta = params.omega.dim();
        let mut omega_flat: Vec<f64> = Vec::with_capacity(n_eta * n_eta);
        for i in 0..n_eta {
            for j in 0..n_eta {
                omega_flat.push(params.omega.matrix[(i, j)]);
            }
        }

        Ok(list!(
            theta_names = params.theta_names.clone(),
            theta = params.theta.clone(),
            theta_fixed = params.theta_fixed.clone(),
            eta_names = params.omega.eta_names.clone(),
            omega = omega_flat,
            omega_dim = n_eta as i32,
            method = method_label,
            warnings = suggested.warnings.clone()
        ))
    })
}

/// An IOV occasion rule in the spelling `ferx_fit(settings = list(iov_occasion =
/// ...))` takes, which `iov_occasion_from_r` reads back to the same rule: an
/// edge's `{}` is the shortest text that parses to the same `f64`.
fn iov_occasion_to_r(rule: &ferx_core::IovOccasionRule) -> String {
    match rule {
        ferx_core::IovOccasionRule::Column => "column".to_string(),
        ferx_core::IovOccasionRule::PerDose => "dose".to_string(),
        ferx_core::IovOccasionRule::TimeWindows(edges) => format!(
            "time({})",
            edges.iter().map(|e| e.to_string()).collect::<Vec<_>>().join(", ")
        ),
    }
}

/// `fit$iov_occasion` as the rule the skeleton records, so `run_sir` /
/// `run_covariance` derive the population's occasions as the fit did (ferx-core
/// #1783). Without it they fall back to the model file's `[fit_options]`, and a
/// rule passed only through `settings =` is refused for want of occasion labels
/// (ferx-r #512). Read by core's own `[fit_options]` parser; "" is `None`, a fit
/// that records no rule.
fn iov_occasion_from_r(
    entry_point: &str,
    value: &str,
) -> std::result::Result<Option<ferx_core::IovOccasionRule>, String> {
    if value.is_empty() {
        return Ok(None);
    }
    let mut opts = ferx_core::FitOptions::default();
    ferx_core::parser::model_parser::apply_fit_option(&mut opts, "iov_occasion", value)
        .map_err(|e| format!("{entry_point}: `fit$iov_occasion`: {e}"))?;
    Ok(Some(opts.iov_occasion))
}

/// The glue's own notes for a simulate / predict step's `simulation_warnings`:
/// the occasion notes `derive_fit_occasions` and `derive_file_occasions` write
/// (ferx-r #523). The field is private to this module, so outside it the only
/// way to get one is from those two functions or `none()`, joined only by core's
/// fingerprint notes (`after_fingerprint`, ferx-r #793) - an arbitrary
/// `Vec<String>`, such as `Population.warnings`, cannot become one. With
/// `CoreDiag` that closes both arguments of `attach_sim_warnings` to the
/// reader's raw list (ferx-r #426 / #432).
mod occasion_notes {
    use super::*;

    /// `Clone` copies notes this module built; it cannot make one from an
    /// arbitrary `Vec<String>` (a contrast's two arms read the same data, so
    /// they carry the same notes, ferx-r #785).
    #[derive(Clone)]
    pub(super) struct OccasionNotes(Vec<String>);

    impl OccasionNotes {
        /// No notes: a step that derives no occasions.
        pub(super) fn none() -> Self {
            OccasionNotes(Vec::new())
        }

        pub(super) fn as_slice(&self) -> &[String] {
            &self.0
        }

        /// The notes as plain strings, for a step whose warnings do not go
        /// through `attach_sim_warnings` (`ferx_rust_calc_npde`).
        pub(super) fn into_vec(self) -> Vec<String> {
            self.0
        }
    }

    /// Give a population read for a from-fit predict / simulate / npde step the
    /// occasion labels the fit derived (ferx-r #523 / #519), as core's
    /// `resolve_fit_inputs` does for `run_sir` / `run_covariance` (#1783). The
    /// readers take no rule: they fill `Subject::occasions` from `iov_column` only,
    /// so under an `iov_occasion = dose | time(...)` rule every subject came back
    /// unlabelled and the engine ran every occasion at kappa = 0 with no message -
    /// a simulation without inter-occasion variability.
    ///
    /// The rule is the fit's (`fit$iov_occasion`, which carries one passed only
    /// through `settings =`); a fit that records none (a `.fitrx` saved before
    /// ferx-core #1783) takes the model file's, with core's note, and is refused
    /// when that derives nothing and the population has no labels either. Returns
    /// the notes for the step's warnings. Run after the level bind and, on the npde
    /// path, after the fingerprint check, which is of the population as read.
    pub(super) fn derive_fit_occasions(
        entry_point: &str,
        parsed: &ParsedModel,
        population: &mut Population,
        iov_occasion: &str,
    ) -> std::result::Result<OccasionNotes, String> {
        derive_fit_occasions_with_rule(entry_point, parsed, population, iov_occasion)
            .map(|(notes, _)| notes)
    }

    /// [`derive_fit_occasions`], also returning the rule it applied (`None` for a
    /// model without kappa). A step that simulates at a fit's kappa-hat passes it as
    /// `SimulateOptions::iov_occasion`: core keys kappa-hat by the labels the fit
    /// derived, and refuses a run that derives them under another rule (ferx-core
    /// #3424, ferx-r #836). Core then re-derives on the labels derived here, which
    /// changes nothing for `dose` or `time(...)`.
    pub(super) fn derive_fit_occasions_with_rule(
        entry_point: &str,
        parsed: &ParsedModel,
        population: &mut Population,
        iov_occasion: &str,
    ) -> std::result::Result<(OccasionNotes, Option<ferx_core::IovOccasionRule>), String> {
        let recorded = iov_occasion_from_r(entry_point, iov_occasion)?;
        if parsed.model.n_kappa == 0 {
            return Ok((OccasionNotes(Vec::new()), None));
        }
        let mut notes = Vec::new();
        let rule = match recorded {
            Some(rule) => rule,
            None => {
                let rule = parsed.fit_options.iov_occasion.clone();
                if rule != ferx_core::IovOccasionRule::Column {
                    notes.push(format!(
                        "{entry_point}: this fit records no IOV occasion rule (it was saved \
                         before ferx recorded one), so the occasions were derived with the \
                         model file's `iov_occasion = {}`. If the fit ran under another rule \
                         (`ferx_fit(settings = list(iov_occasion = ...))`), these results are \
                         wrong: refit so the rule is recorded.",
                        iov_occasion_to_r(&rule)
                    ));
                } else if population.subjects.iter().all(|s| s.occasions.is_empty()) {
                    return Err(format!(
                        "{entry_point}: this fit records no IOV occasion rule (it was saved \
                         before ferx recorded one), the model file sets no `iov_occasion` and \
                         the data carries no occasion labels, so the per-occasion kappas \
                         cannot be assigned to occasions. Refit so the rule is recorded, or \
                         give the data the occasion column the model's `iov_column` names."
                    ));
                }
                rule
            }
        };
        apply_occasion_rule(population, &rule);
        Ok((OccasionNotes(notes), Some(rule)))
    }

    /// A design read without a fit: occasions from the model file's own
    /// `iov_occasion` rule, as `fit()` would derive them (ferx-r #523). A no-op for
    /// a model without kappa or under a `Column` rule. Returns core's override note
    /// when the file also names an `iov_column`, whose labels the rule replaces, as
    /// `fit()` warns (`apply_iov_occasion_rule`'s `had_column`).
    pub(super) fn derive_file_occasions(parsed: &ParsedModel, population: &mut Population) -> OccasionNotes {
        let rule = &parsed.fit_options.iov_occasion;
        if parsed.model.n_kappa == 0 || *rule == ferx_core::IovOccasionRule::Column {
            return OccasionNotes(Vec::new());
        }
        apply_occasion_rule(population, rule);
        OccasionNotes(if parsed.fit_options.iov_column.is_some() {
            vec!["iov_occasion is set in [fit_options], so the model-side occasion rule is used and \
                  the iov_column dataset column is ignored."
                .to_string()]
        } else {
            Vec::new()
        })
    }

    /// The notes core's `PopulationFingerprint::verify` returns for data re-read
    /// as the fit read it (ferx-r #1814 / #793), e.g. a fingerprint in another
    /// ferx version's encoding that could not be compared. Private like
    /// `OccasionNotes`: only `verify_fit_fingerprint` builds one, so what joins a
    /// step's `simulation_warnings` this way is core's verify notes and nothing
    /// else.
    pub(super) struct FingerprintNotes(Vec<String>);

    impl FingerprintNotes {
        /// No notes: a step that checks no fingerprint.
        pub(super) fn none() -> Self {
            FingerprintNotes(Vec::new())
        }
    }

    impl OccasionNotes {
        /// The fingerprint notes, then these: the order `ferx_calc_npde` has
        /// always raised them in.
        pub(super) fn after_fingerprint(self, fingerprint: FingerprintNotes) -> Self {
            OccasionNotes([fingerprint.0, self.0].concat())
        }
    }

    /// Check a population re-read for a from-fit step against the fit's
    /// `population_fingerprint` (ferx-core #1814): the same checks and
    /// `E_POPULATION_MISMATCH` refusal as `run_sir` / `run_covariance`. ""
    /// checks nothing (R passes it unless the model and data are the fit's
    /// own). `mismatch_prefix` leads a refusal's text.
    pub(super) fn verify_fit_fingerprint(
        entry_point: &str,
        mismatch_prefix: &str,
        fingerprint: &str,
        model: &CompiledModel,
        population: &Population,
    ) -> std::result::Result<FingerprintNotes, String> {
        if fingerprint.is_empty() {
            return Ok(FingerprintNotes::none());
        }
        let fp: ferx_core::PopulationFingerprint = serde_json::from_str(fingerprint)
            .map_err(|e| format!("{entry_point}: `fit$population_fingerprint`: {e}"))?;
        fp.verify(model, population)
            .map(FingerprintNotes)
            .map_err(|e| engine_refusal(mismatch_prefix, e))
    }
}

use occasion_notes::{
    derive_file_occasions, derive_fit_occasions, derive_fit_occasions_with_rule,
    verify_fit_fingerprint, FingerprintNotes, OccasionNotes,
};

/// Core's `apply_iov_occasion_rule` (`api/validation.rs`), which is
/// `pub(crate)`: each subject's occasion labels derived from a model-side rule,
/// for its observations, doses, pk-only rows and reset rows. A copy, kept in
/// step with core's, until the engine derives them itself: `compute_npde_npd`
/// takes the rule since ferx-core #1987 (after this pin), and `simulate` /
/// `simulate_with_uncertainty` will with #1979 (ferx-core #1955). Applying the
/// same rule twice is harmless, so a pin past those can drop this in steps. A
/// `Column` rule derives nothing and leaves the labels the reader filled.
fn apply_occasion_rule(population: &mut Population, rule: &ferx_core::IovOccasionRule) {
    // Occasion of a time under strictly increasing breakpoints: the number of
    // edges at or before it (`time(24, 48)` -> 0 | 1 | 2).
    let window_occ =
        |edges: &[f64], t: f64| -> u32 { edges.iter().filter(|&&e| e <= t).count() as u32 };
    for s in population.subjects.iter_mut() {
        match rule {
            ferx_core::IovOccasionRule::Column => return,
            // Observations, doses, pk-only and reset rows on the one internal event
            // clock, so a dose and its co-timed samples share a window.
            ferx_core::IovOccasionRule::TimeWindows(edges) => {
                s.occasions = s.obs_times.iter().map(|&t| window_occ(edges, t)).collect();
                s.dose_occasions = s.doses.iter().map(|d| window_occ(edges, d.time)).collect();
                s.pk_only_occasions = s.pk_only_times.iter().map(|&t| window_occ(edges, t)).collect();
                s.reset_occasions = s.reset_times.iter().map(|&t| window_occ(edges, t)).collect();
            }
            // Each distinct dose time opens an occasion (co-timed doses share
            // one); a record belongs to the latest dose at or before it, and a
            // record before the first dose to occasion 0.
            ferx_core::IovOccasionRule::PerDose => {
                let mut dose_times: Vec<f64> = Vec::new();
                let mut dose_occ = Vec::with_capacity(s.doses.len());
                for d in &s.doses {
                    if dose_times.last() != Some(&d.time) {
                        dose_times.push(d.time);
                    }
                    dose_occ.push(dose_times.len().saturating_sub(1) as u32);
                }
                s.dose_occasions = dose_occ;
                let occ_at =
                    |t: f64| dose_times.partition_point(|&d| d <= t).saturating_sub(1) as u32;
                s.occasions = s.obs_times.iter().map(|&t| occ_at(t)).collect();
                s.pk_only_occasions = s.pk_only_times.iter().map(|&t| occ_at(t)).collect();
                s.reset_occasions = s.reset_times.iter().map(|&t| occ_at(t)).collect();
            }
        }
    }
}

/// What a settings record without one of its keys is read as (ferx-r #535).
/// The answer is the setting the engine that wrote the record ran under, which
/// is not always `FitOptions::default()`: a key a later ferx-core started to
/// record is absent from every older record, and the fill must re-score such a
/// fit as it ran. It applies to a record R holds in memory (`fit$scoring_settings`
/// of an R object built before that key existed, e.g. kept with `saveRDS()`).
/// ferx-core's `.fitrx` reader fills only `inner_kick`, the covariate-NN strengths
/// and `keep_diagnostics`; it refuses a bundle record missing any other key, since
/// every bundle it can load carries them (its format-1 fills went in ferx-core
/// #2695; ferx-r #864).
#[derive(Clone, Copy, PartialEq, Debug)]
enum MissingKey {
    /// In every record since the record existed (ferx-core #1758 / #1805): a
    /// record without it was edited or damaged, and is refused by name, as
    /// ferx-core's wire refuses it.
    Refuse,
    /// Recorded since a later ferx-core; an older record is read as having run
    /// under this `[fit_options]` text.
    Fill(&'static str),
    /// Recorded since a later ferx-core; a record from before it is left at
    /// today's `FitOptions::default()`.
    EngineDefault,
    /// An optional value (`Option` in ferx-core's record): absent, or NA, is
    /// unrecorded (`None`), and a post-hoc step keeps the caller's value, as
    /// ferx-core's wire reads a record without it.
    Unrecorded,
}

/// One key of a settings record: its list name, the `[fit_options]` key it is,
/// and what a record without it is read as.
struct RecordKey {
    name: &'static str,
    key: &'static str,
    missing: MissingKey,
}

const fn record_key(name: &'static str, key: &'static str, missing: MissingKey) -> RecordKey {
    RecordKey { name, key, missing }
}

/// The `[fit_options]` keys of `fit$scoring_settings`, one per `ScoringSettings`
/// field and spelled like it (ferx-core #1805), each with its missing-key fill:
/// the one place the migration policy lives (ferx-r #535). `scoring_settings_to_r`
/// writes exactly these names and refuses to write a record whose names differ,
/// so a field ferx-core adds fails to compile there and then, once written, fails
/// every record until it has a row here - and a row cannot be written without
/// deciding its `MissingKey`.
const SCORING_KEYS: &[RecordKey] = &[
    record_key("inner_maxiter", "inner_maxiter", MissingKey::Refuse),
    record_key("inner_tol", "inner_tol", MissingKey::Refuse),
    // Absent from a `sir.settings` block written between ferx-core #1758 and
    // #426; left at today's default.
    record_key("inner_restarts", "inner_restarts", MissingKey::EngineDefault),
    // Absent from a record written before ferx-core #2013, whose fit ran no
    // inner screen: `0` - not today's default (`100`), which would screen
    // where the fit did not.
    record_key("inner_screen", "inner_screen", MissingKey::Fill("0")),
    // Absent from a record written before ferx-core #2095, whose fit ran no
    // flip-flop twin seed: `false` - not today's default (`true`), which would
    // seed where the fit did not.
    record_key("inner_twin_seed", "inner_twin_seed", MissingKey::Fill("false")),
    // Absent from a record written before ferx-core #3159, whose fit kicked no
    // inner solve: `false` (`InnerKick::Never`), as ferx-core's wire fills it -
    // not today's default (`auto`, ferx-core #3219), which kicks a kink-flagged
    // model where the fit did not. A logical `TRUE`/`FALSE` from an older
    // record reads as `true`/`false` (`Always`/`Never`).
    record_key("inner_kick", "inner_kick", MissingKey::Fill("false")),
    record_key("mu_referencing", "mu_referencing", MissingKey::Refuse),
    record_key("n_agq", "n_agq", MissingKey::Refuse),
    record_key("inner_optimizer", "inner_optimizer", MissingKey::Refuse),
    record_key("ebe_warm_start", "ebe_warm_start", MissingKey::Refuse),
    record_key("ode_reltol", "ode_reltol", MissingKey::Refuse),
    record_key("ode_abstol", "ode_abstol", MissingKey::Refuse),
    record_key("ode_max_steps", "ode_max_steps", MissingKey::Refuse),
    record_key("ode_method", "ode_method", MissingKey::Refuse),
    record_key("ode_stiff_abort_after", "ode_stiff_abort_after", MissingKey::Refuse),
    record_key("ode_auto_switch", "ode_auto_switch", MissingKey::Refuse),
    // Absent from a record written before ferx-core #1835: `auto`, and a
    // post-hoc step on that fit takes the caller's route as it did before.
    record_key("gradient_method", "gradient_method", MissingKey::Fill("auto")),
    // The covariate-NN penalty strengths the stage's objective carried (ferx-core
    // #1352); a recorded one wins over the caller's. Absent from a record written
    // before #1352, and NA when unrecorded.
    record_key("nn_l2_lambda", "nn_l2", MissingKey::Unrecorded),
    record_key("nn_smooth_lambda", "nn_smooth", MissingKey::Unrecorded),
];

/// `fit$sir_settings` names beside its nested `scoring` list, with the
/// `[fit_options]` key each one is (ferx-core #1758), and the missing-key fill
/// as for `SCORING_KEYS`. The first six have been on the record since it existed.
const SIR_KEYS: &[RecordKey] = &[
    record_key("samples", "sir_samples", MissingKey::Refuse),
    record_key("resamples", "sir_resamples", MissingKey::Refuse),
    record_key("seed", "sir_seed", MissingKey::Refuse),
    record_key("df", "sir_df", MissingKey::Refuse),
    record_key("scale", "sir_scale", MissingKey::Refuse),
    record_key("keep_samples", "sir_keep_samples", MissingKey::Refuse),
    // Absent from a record written before ferx-core #3540, which kept no per-draw
    // record: `false`, as ferx-core's wire fills it - not today's default
    // (`true`). It changes no result, and `run_sir` takes the caller's value, not
    // the record's.
    record_key("keep_diagnostics", "sir_keep_diagnostics", MissingKey::Fill("false")),
];

/// Refuse to write a record whose names are not `keys` (plus `nested`) in that
/// order: a field added to the struct but not to its key table (ferx-r #535).
fn check_record_names(
    field: &str,
    list: &List,
    keys: &[RecordKey],
    nested: Option<&str>,
) -> std::result::Result<(), String> {
    let written: Vec<&str> = list.names().map(|n| n.collect()).unwrap_or_default();
    let expected: Vec<&str> = keys.iter().map(|k| k.name).chain(nested).collect();
    if written != expected {
        return Err(format!(
            "internal: {field} writes {written:?}, but its key table in the glue lists \
             {expected:?}; give the new key a row, with its missing-key fill"
        ));
    }
    Ok(())
}

/// An enum setting as its `[fit_options]` token: ferx-core serialises
/// `InnerOptimizer`, `InnerKick`, `OdeMethod` and `SirScale` as exactly that spelling, the one
/// its `.fitrx` writes (#1758). Takes `serde_json::to_value(&setting)`.
fn fit_option_token(
    value: serde_json::Result<serde_json::Value>,
) -> std::result::Result<String, String> {
    match value {
        Ok(serde_json::Value::String(s)) => Ok(s),
        other => Err(format!("internal: a settings enum did not serialise to a token: {other:?}")),
    }
}

/// A count as R holds it: an integer, or a double past `i32::MAX`.
fn count_to_r(n: usize) -> Robj {
    i32::try_from(n).map(Robj::from).unwrap_or_else(|_| Robj::from(n as f64))
}

/// `fit$scoring_settings`: the inner-loop and ODE settings of the stage that
/// produced the fit's estimates (ferx-core #1805), one element per field under
/// its `[fit_options]` name, enums as their tokens, and `ode_stiff_abort_after`
/// NA when the budget is off. Destructured without `..`, so a field ferx-core
/// adds fails to compile here instead of going missing from the fit.
fn scoring_settings_to_r(s: &ferx_core::ScoringSettings) -> std::result::Result<Robj, String> {
    let ferx_core::ScoringSettings {
        inner_maxiter,
        inner_tol,
        inner_restarts,
        inner_screen,
        inner_twin_seed,
        inner_kick,
        mu_referencing,
        n_agq,
        inner_optimizer,
        ebe_warm_start,
        ode_reltol,
        ode_abstol,
        ode_max_steps,
        ode_method,
        ode_stiff_abort_after,
        ode_auto_switch,
        gradient_method,
        nn_l2_lambda,
        nn_smooth_lambda,
    } = s;
    let unrecorded_to_r = |v: &Option<f64>| v.map(Robj::from).unwrap_or_else(|| Rfloat::na().into());
    let out = list!(
        inner_maxiter = count_to_r(*inner_maxiter),
        inner_tol = *inner_tol,
        inner_restarts = count_to_r(*inner_restarts),
        inner_screen = count_to_r(*inner_screen),
        inner_twin_seed = *inner_twin_seed,
        inner_kick = fit_option_token(serde_json::to_value(inner_kick))?,
        mu_referencing = *mu_referencing,
        n_agq = count_to_r(*n_agq),
        inner_optimizer = fit_option_token(serde_json::to_value(inner_optimizer))?,
        ebe_warm_start = *ebe_warm_start,
        ode_reltol = *ode_reltol,
        ode_abstol = *ode_abstol,
        ode_max_steps = count_to_r(*ode_max_steps),
        ode_method = fit_option_token(serde_json::to_value(ode_method))?,
        // NA_integer_ is i32::MIN in R.
        ode_stiff_abort_after = ode_stiff_abort_after
            .map(|v| count_to_r(v as usize))
            .unwrap_or_else(|| Robj::from(i32::MIN)),
        ode_auto_switch = *ode_auto_switch,
        gradient_method = fit_option_token(serde_json::to_value(gradient_method))?,
        // NA_real_ when unrecorded.
        nn_l2_lambda = unrecorded_to_r(nn_l2_lambda),
        nn_smooth_lambda = unrecorded_to_r(nn_smooth_lambda)
    );
    check_record_names("fit$scoring_settings", &out, SCORING_KEYS, None)?;
    Ok(out.into())
}

/// `fit$sir_settings`: the settings a SIR run scored its draws under (ferx-core
/// #1758), with the scoring half nested as `scoring` in `fit$scoring_settings`'
/// layout. The seed is the resolved one, a double so a `u64` survives.
fn sir_settings_to_r(
    s: &ferx_core::estimation::sir::SirSettings,
) -> std::result::Result<Robj, String> {
    let ferx_core::estimation::sir::SirSettings {
        samples,
        resamples,
        seed,
        df,
        scale,
        keep_samples,
        keep_diagnostics,
        scoring,
    } = s;
    let out = list!(
        samples = count_to_r(*samples),
        resamples = count_to_r(*resamples),
        seed = *seed as f64,
        df = *df,
        scale = fit_option_token(serde_json::to_value(scale))?,
        keep_samples = *keep_samples,
        keep_diagnostics = *keep_diagnostics,
        scoring = scoring_settings_to_r(scoring)?
    );
    check_record_names("fit$sir_settings", &out, SIR_KEYS, Some("scoring"))?;
    Ok(out.into())
}

/// One element of a settings record as the text `[fit_options]` reads for its
/// key. A double prints as the shortest text that parses back to the same
/// `f64`, so a recorded tolerance survives bit for bit; NA becomes `na_text`.
fn record_value_text(v: &Robj, na_text: &str) -> std::result::Result<String, String> {
    if v.len() != 1 {
        return Err(format!("expected a single value, got {} values", v.len()));
    }
    match v.rtype() {
        Rtype::Logicals => {
            let b = v.as_logical_slice().map(|s| s[0]).unwrap_or(Rbool::na());
            Ok(if b.is_na() {
                na_text.to_string()
            } else if b.is_true() {
                "true".to_string()
            } else {
                "false".to_string()
            })
        }
        Rtype::Integers => {
            let i = v.as_integer_slice().map(|s| s[0]).unwrap_or(i32::MIN);
            Ok(if i == i32::MIN { na_text.to_string() } else { i.to_string() })
        }
        Rtype::Doubles => {
            let x = v.as_real_slice().map(|s| s[0]).unwrap_or(f64::NAN);
            Ok(if x.is_nan() { na_text.to_string() } else { x.to_string() })
        }
        Rtype::Strings => v
            .as_str()
            .map(str::to_string)
            .ok_or_else(|| "expected a string".to_string()),
        other => Err(format!("expected a logical, number or string, got {other:?}")),
    }
}

/// A single NA of any atomic type: an unrecorded optional value.
fn is_na_scalar(v: &Robj) -> bool {
    v.len() == 1
        && match v.rtype() {
            Rtype::Logicals => v.as_logical_slice().map_or(false, |s| s[0].is_na()),
            Rtype::Integers => v.as_integer_slice().map_or(false, |s| s[0] == i32::MIN),
            Rtype::Doubles => v.as_real_slice().map_or(false, |s| s[0].is_nan()),
            _ => false,
        }
}

/// How to recover from a settings record this ferx cannot read, for a record
/// on a fit in memory (`fit$scoring_settings`, `fit$sir_settings$scoring`):
/// drop the record, and the step runs as on a fit that records none (ferx-r
/// #535): under the model file's settings, with the caller's explicit
/// arguments passed as engine options rather than written into a synthesised
/// default record, whose `ode_abstol` would override the file's (ferx-core
/// #3579). Empty for a record read from a bundle: core's reader skips a key this
/// ferx does not know there, and `ferx_load_fit()` warns (ferx-r #857).
/// `fix` is the edit that repairs the record in place.
fn record_recovery_hint(field: &str, fix: &str) -> String {
    let mut parts = field.split('$');
    match (parts.next(), parts.next()) {
        (Some("fit"), Some(record)) => format!(
            ". {fix}, or set `fit${record} <- NULL` to run as on a fit that records no \
             {record}"
        ),
        _ => String::new(),
    }
}

/// Apply a recorded settings list to `opts` through ferx-core's own
/// `[fit_options]` parser, one key at a time, so the record is held to the
/// domain and spellings `ferx_fit(settings =)` and a model file are. `keys`
/// names each list element, its `[fit_options]` key and its missing-key fill;
/// the list may name only those (plus `nested`, handed back for the caller to
/// decode). A missing key is filled from its row, or refused when the row says
/// so; an unknown key is refused by name (ferx-r #535). Unlike ferx-core's
/// serde wire, which ignores an unknown key, the glue refuses it: on a fit in
/// memory it is an edit; in a bundle's record core's reader skips it, and
/// `ferx_load_fit()` warns (ferx-r #857).
fn apply_settings_record(
    entry_point: &str,
    field: &str,
    record: &Robj,
    keys: &[RecordKey],
    nested: Option<&str>,
    opts: &mut FitOptions,
) -> std::result::Result<Option<Robj>, String> {
    let list = record
        .as_list()
        .ok_or_else(|| format!("{entry_point}: `{field}`: expected a list"))?;
    let given: HashMap<&str, Robj> = list.iter().collect();
    let mut unknown: Vec<&str> = given
        .keys()
        .copied()
        .filter(|name| !keys.iter().any(|k| k.name == *name) && Some(*name) != nested)
        .collect();
    unknown.sort_unstable();
    if let Some(name) = unknown.first() {
        return Err(format!(
            "{entry_point}: `{field}`: unknown key \"{name}\", a setting this ferx does not \
             know{}",
            record_recovery_hint(field, "Remove that key")
        ));
    }
    for RecordKey { name, key, missing } in keys {
        let filled;
        let v = match (given.get(name), missing) {
            // Absent or NA: set to `None` by the caller (`clear_unrecorded`).
            (None, MissingKey::Unrecorded) => continue,
            (Some(v), MissingKey::Unrecorded) if is_na_scalar(v) => continue,
            (Some(v), _) => v,
            // Left at `FitOptions::default()`.
            (None, MissingKey::EngineDefault) => continue,
            (None, MissingKey::Fill(text)) => {
                filled = Robj::from(*text);
                &filled
            }
            (None, MissingKey::Refuse) => {
                return Err(format!(
                    "{entry_point}: `{field}`: missing key \"{name}\"{}",
                    record_recovery_hint(field, "Restore it")
                ));
            }
        };
        // NA is "budget off" for the one optional count, and the parser's own
        // refusal for every other key.
        let na_text = if *key == "ode_stiff_abort_after" { "off" } else { "" };
        let text = record_value_text(v, na_text)
            .map_err(|e| format!("{entry_point}: `{field}${name}`: {e}"))?;
        // `Ok(false)` is a key the parser does not know: a record name here
        // spelled differently from ferx-core's, which would otherwise leave the
        // setting at its default without a word.
        let known = ferx_core::parser::model_parser::apply_fit_option(opts, key, &text)
            .map_err(|e| format!("{entry_point}: `{field}`: {e}"))?;
        if !known {
            return Err(format!(
                "internal: `{field}${name}` maps to `[fit_options]` key `{key}`, which \
                 ferx-core does not know"
            ));
        }
    }
    match nested {
        None => Ok(None),
        Some(n) => given.get(n).cloned().map(Some).ok_or_else(|| {
            format!(
                "{entry_point}: `{field}`: missing key \"{n}\"{}",
                record_recovery_hint(field, "Restore it")
            )
        }),
    }
}

/// `fit$scoring_settings` read back into the record `run_covariance` /
/// `run_sir` take (ferx-r #511); NULL is `None`, a fit that records none.
/// `field` names the record in an error (`fit$scoring_settings`).
fn scoring_settings_from_r(
    entry_point: &str,
    field: &str,
    record: &Robj,
) -> std::result::Result<Option<ferx_core::ScoringSettings>, String> {
    if record.is_null() {
        return Ok(None);
    }
    let mut opts = FitOptions::default();
    apply_settings_record(entry_point, field, record, SCORING_KEYS, None, &mut opts)?;
    let mut scoring = ferx_core::ScoringSettings::from_options(&opts);
    clear_unrecorded(&mut scoring, record);
    Ok(Some(scoring))
}

/// The record of a run that changed nothing, which R edits an explicit argument
/// into on a fit that records none: `ScoringSettings::default()` with every
/// `MissingKey::Unrecorded` field unrecorded. Its `Some(0.0)` NN strengths
/// would otherwise win over the model file's, as a recorded strength does
/// (ferx-core #1352), and score a regularized fit without its penalty.
fn default_scoring_record() -> ferx_core::ScoringSettings {
    let mut scoring = ferx_core::ScoringSettings::default();
    clear_unrecorded(&mut scoring, &Robj::from(()));
    scoring
}

/// Set to `None` each `MissingKey::Unrecorded` field that `record` (a scoring
/// record list, already through `apply_settings_record`) leaves out or holds
/// as NA: `from_options` records every field, but an unrecorded one must keep
/// the caller's value, as ferx-core's wire reads it.
fn clear_unrecorded(scoring: &mut ferx_core::ScoringSettings, record: &Robj) {
    let given: HashMap<&str, Robj> =
        record.as_list().map(|l| l.iter().collect()).unwrap_or_default();
    let unrecorded = |name: &str| match given.get(name) {
        None => true,
        Some(v) => is_na_scalar(v),
    };
    for RecordKey { name, missing, .. } in SCORING_KEYS {
        if *missing != MissingKey::Unrecorded || !unrecorded(name) {
            continue;
        }
        match *name {
            "nn_l2_lambda" => scoring.nn_l2_lambda = None,
            "nn_smooth_lambda" => scoring.nn_smooth_lambda = None,
            other => unreachable!("SCORING_KEYS row `{other}` is Unrecorded but has no field here"),
        }
    }
}

/// `fit$sir_settings` read back into the record `run_sir` resolves its options
/// from (ferx-r #472); NULL is `None`, a fit whose SIR did not run.
fn sir_settings_from_r(
    entry_point: &str,
    field: &str,
    record: &Robj,
) -> std::result::Result<Option<ferx_core::estimation::sir::SirSettings>, String> {
    if record.is_null() {
        return Ok(None);
    }
    let mut opts = FitOptions::default();
    let scoring = apply_settings_record(
        entry_point,
        field,
        record,
        SIR_KEYS,
        Some("scoring"),
        &mut opts,
    )?
    .unwrap_or_else(|| Robj::from(()));
    apply_settings_record(
        entry_point,
        &format!("{field}$scoring"),
        &scoring,
        SCORING_KEYS,
        None,
        &mut opts,
    )?;
    let mut sir = ferx_core::estimation::sir::SirSettings::from_options(&opts);
    clear_unrecorded(&mut sir.scoring, &scoring);
    Ok(Some(sir))
}

/// A `.fitrx` `sir.settings` block (ferx-core's `SirSettingsWire`) as the nested
/// list `fit$sir_settings` is: the scoring keys sit flattened beside the SIR
/// ones on the wire. A scoring key the block lacks (`inner_restarts`, absent
/// between ferx-core #1758 and #426; `inner_screen`, absent before #2013;
/// `inner_twin_seed`, absent before #2095) is
/// filled by the decoder from `SCORING_KEYS`, as for the top-level record. Any other name stays at the top
/// level, where the decoder refuses it by name.
fn sir_settings_unflatten(record: &Robj) -> std::result::Result<Robj, String> {
    let list = record
        .as_list()
        .ok_or_else(|| "expected a list".to_string())?;
    let (mut top_names, mut top_values) = (Vec::new(), Vec::new());
    let (mut sc_names, mut sc_values) = (Vec::new(), Vec::new());
    for (name, value) in list.iter() {
        if SCORING_KEYS.iter().any(|k| k.name == name) {
            sc_names.push(name.to_string());
            sc_values.push(value);
        } else {
            top_names.push(name.to_string());
            top_values.push(value);
        }
    }
    let scoring = List::from_names_and_values(sc_names, sc_values)
        .map_err(|e| format!("internal: {e}"))?;
    top_names.push("scoring".to_string());
    top_values.push(scoring.into());
    Ok(List::from_names_and_values(top_names, top_values)
        .map_err(|e| format!("internal: {e}"))?
        .into())
}

/// A settings record held to ferx-core's `[fit_options]` domain and written
/// back in the shape `ferx_fit()` gives it (ferx-r #511 / #472), so a list
/// read from a `.fitrx` bundle - where JSON loses integer-vs-double - comes
/// back `identical()` to the fit's, and a record edited into something the
/// engine refuses is refused by name.
///
/// @param kind `"scoring_settings"`, `"sir_settings"`, or `"sir_settings_wire"`
///   (a `.fitrx` `sir.settings` block, scoring keys flattened).
/// @param record The record, or NULL for the engine's default record: the
///   settings of a run that changed nothing, which `ferx_sir()` /
///   `ferx_covariance()` edit an explicit argument into.
/// @param entry_point,field Name the caller and the record in an error.
/// @return The record as a named list.
#[extendr]
fn ferx_rust_settings_record(kind: &str, record: Robj, entry_point: &str, field: &str) -> Robj {
    entry(move || {
        let robj = match kind {
            "scoring_settings" => scoring_settings_to_r(
                &scoring_settings_from_r(entry_point, field, &record)?
                    .unwrap_or_else(default_scoring_record),
            )?,
            "sir_settings" | "sir_settings_wire" => {
                let record = if kind == "sir_settings_wire" && !record.is_null() {
                    sir_settings_unflatten(&record)
                        .map_err(|e| format!("{entry_point}: `{field}`: {e}"))?
                } else {
                    record
                };
                sir_settings_to_r(&sir_settings_from_r(entry_point, field, &record)?.unwrap_or_else(
                    || ferx_core::estimation::sir::SirSettings {
                        scoring: default_scoring_record(),
                        ..Default::default()
                    },
                ))?
            }
            other => return Err(format!("internal: unknown settings record kind `{other}`")),
        };
        Ok(robj)
    })
}

/// The worker-pool width of a standalone `ferx_sir()` / `ferx_covariance()`
/// step (ferx-r #527), and the width to report as its `n_threads_used`.
///
/// `threads > 0` pins the pool; anything else leaves `FitOptions::threads`
/// unset, which the engine runs on its default width. That width is read
/// through `PoolPlan::from_budget(0, 1)`, which resolves a zero budget with
/// the same function the engine sizes an unpinned pool with. The skeleton's
/// own `n_threads_used` is a placeholder, so the engine's result cannot say.
fn posthoc_step_threads(threads: i32) -> (Option<usize>, i32) {
    if threads > 0 {
        (Some(threads as usize), threads)
    } else {
        let n = ferx_core::PoolPlan::from_budget(0, 1).threads_per_fit();
        (None, n as i32)
    }
}

/// `FitResult::sir_resamples_columns` (ferx-core #1863) as R columns, one row per
/// column of `fit$sir_resamples`: the engine's coordinate `name`, its `block` and its
/// `packing`, the last two spelled as `.fitrx` spells them. NULL when the fit has
/// none: no kept draws, or a bundle written before #1863.
fn sir_resamples_columns_to_r(
    columns: Option<&[ferx_core::estimation::parameterization::PackedColumn]>,
) -> Robj {
    let Some(columns) = columns.filter(|c| !c.is_empty()) else { return r_null() };
    let wire = |v: serde_json::Result<serde_json::Value>| {
        v.ok().and_then(|v| v.as_str().map(String::from)).unwrap_or_default()
    };
    list!(
        name = columns.iter().map(|c| c.name.clone()).collect::<Vec<String>>(),
        block = columns.iter().map(|c| wire(serde_json::to_value(c.block))).collect::<Vec<String>>(),
        packing = columns.iter().map(|c| wire(serde_json::to_value(c.packing))).collect::<Vec<String>>()
    )
    .into()
}

/// A fit's kept SIR draws, read from its bundle, labelled and on the scale asked for
/// (ferx-r #848).
///
/// The labels are `cov_matrix`'s ([`packed_parameter_entries`]), from the bundle's own
/// model. On the reported scale each draw is unpacked with core's `unpack_params`, the
/// back-transform SIR's intervals are computed with: theta as declared, Omega and kappa
/// variances and covariances, sigma as the fit stores it, `block_sigma` correlations as
/// rho. On the packed scale the draws are returned as stored.
///
/// @param bundle The fit's bundle.
/// @param reported TRUE for the reported scale, FALSE for the packed one.
/// @return A list: `labels`, one per column; `values`, the draws row-major; `n`, the
///   number of draws.
/// @export
#[extendr]
fn ferx_rust_sir_samples(bundle: Raw, reported: bool) -> List {
    entry(move || {
        use ferx_core::estimation::parameterization::{coordinate_columns, unpack_params};
        let bytes = bundle.as_slice();
        let prepared = prepare_bundle(bytes)?;
        let for_core = prepared.bytes.as_deref().unwrap_or(bytes);
        let loaded = ferx_core::io::fitrx::load_fit_from_bytes_without_population(for_core)
            .map_err(|e| format!("cannot read this fit's bundle: {e}"))?;
        let fit = loaded.fit;
        check_loaded_fit(&fit)?;
        let draws = fit
            .sir_resamples_packed
            .as_ref()
            .filter(|d| !d.is_empty())
            .ok_or("the fit kept no SIR draws: run SIR with `sir_keep_samples = TRUE`")?;
        let parsed = loaded_model(&fit, &loaded.model_source)
            .ok_or("cannot read the fit's model from its bundle, which the draws' labels need")?;
        let model = &parsed.model;
        let template = &model.default_params;
        let columns = coordinate_columns(template);
        // The descriptor the engine wrote with the draws says how they were packed;
        // the model's layout must be that one, or the labels and the back-transform
        // would be another model's.
        let layout_matches = fit.sir_resamples_columns.as_ref().is_none_or(|c| *c == columns);
        if !layout_matches || draws[0].len() != columns.len() {
            return Err(format!(
                "the fit's SIR draws have {} columns that do not match its model's {} \
                 packed parameters",
                draws[0].len(),
                columns.len()
            ));
        }
        let labels: Vec<String> =
            packed_parameter_entries(model, template).into_iter().map(|(l, _)| l).collect();
        let mut values = Vec::with_capacity(draws.len() * labels.len());
        for draw in draws {
            if reported {
                let p = unpack_params(draw, template);
                values.extend(packed_parameter_entries(model, &p).into_iter().map(|(_, v)| v));
            } else {
                values.extend_from_slice(draw);
            }
        }
        Ok(list!(labels = labels, values = values, n = draws.len() as i32))
    })
}

/// Standalone SIR: run Sampling Importance Resampling against an existing fit and
/// return the new fit's bundle.
///
/// The fit is read from its bundle, whole, and `ferx_core::run_sir` runs on it. Core
/// re-reads the model and the data from the paths given and checks them against the
/// hashes the fit recorded, so a fit that has moved names where its files are now.
///
/// @param bundle The fit's bundle.
/// @param model_path Path to the fit's `.ferx` model file.
/// @param data_path Path to the fit's data file.
/// @param sir_settings The SIR record to run under, with the caller's arguments edited
///   in; NULL keeps the fit's. Every setting comes from it: default options defer to
///   the record (ferx-r #472).
/// @param option_keys,option_values The caller's SIR arguments as `[fit_options]`
///   key / value strings (`sir_samples`, `sir_resamples`, `sir_seed`, `sir_df`,
///   `sir_scale`, `sir_keep_samples`), on a fit that records neither a SIR nor a
///   scoring record: with no record to edit them into they go to the engine as
///   options (ferx-core #3579). Empty on a fit with a record.
/// @param threads Worker threads the step runs on: `0` the engine default, `n > 0`
///   pinned. `ferx_sir()` passes the fit's `n_threads_used` unless told otherwise
///   (ferx-r #527).
/// @param verbose When TRUE, the engine prints progress to stderr.
/// @return The new fit's bundle.
/// @export
#[extendr]
fn ferx_rust_sir(
    bundle: Raw,
    model_path: &str,
    data_path: &str,
    sir_settings: Robj,
    option_keys: Vec<String>,
    option_values: Vec<String>,
    threads: i32,
    verbose: bool,
) -> Raw {
    entry(move || {
        let bytes = bundle.as_slice();
        let read = read_bundle_fit(bytes)?;
        let mut fit = read.fit.clone();
        // Hash-checked before anything else, so an edited model file is refused for
        // that, in core's own text, and not for what the edit changed.
        let src = read_fit_model(
            "ferx_sir",
            model_path,
            fit.model_hash.as_deref().unwrap_or_default(),
        )?;
        check_step_fit("ferx_sir", &fit, &src.parsed.model)?;
        fit.model_path = Some(model_path.to_string());
        fit.data_path = Some(data_path.to_string());
        if !sir_settings.is_null() {
            fit.sir_settings = sir_settings_from_r("ferx_sir", "sir_settings", &sir_settings)?;
        }
        let mut opts = FitOptions::default();
        opts.interaction = fit.interaction;
        opts.verbose = verbose;
        apply_option_strings(
            &mut opts,
            "ferx_sir",
            "the argument",
            &SIR_ARGUMENT_KEYS,
            &option_keys,
            &option_values,
        )?;
        let (step_threads, n_threads_used) = posthoc_step_threads(threads);
        opts.threads = step_threads;

        // None for model and population: core re-parses and re-reads from the paths,
        // which is what fires the integrity check.
        let mut new_fit = ferx_core::run_sir(&fit, None, None, &opts)
            .map_err(|e| engine_refusal("ferx_sir: ", e))?;
        new_fit.n_threads_used = n_threads_used as usize;
        Ok(Raw::from_bytes(&rewritten_bundle(&new_fit, &read)?))
    })
}

/// Run the FD-Hessian covariance step against an existing fit and return the new
/// fit's bundle.
///
/// The covariance-step analogue of `ferx_rust_sir`: the fit is read from its bundle,
/// whole, and `ferx_core::run_covariance` runs on it, the step `fit()` runs inline.
///
/// @param bundle The fit's bundle.
/// @param model_path Path to the fit's `.ferx` model file.
/// @param data_path Path to the fit's data file.
/// @param scoring_settings The scoring record to run under, with the caller's arguments
///   edited in; NULL keeps the fit's. The new fit records the fit's own either way: it
///   describes how the estimates were scored, which this step did not change.
/// @param option_keys,option_values The caller's scoring arguments as `[fit_options]`
///   key / value strings (only `mu_referencing`), on a fit that records no scoring
///   settings: with no record to edit them into they go to the engine as options,
///   which no record overrides (ferx-core #3579). Empty on a fit with a record.
/// @param covariance_method Covariance estimator: "r"/"hessian", "s"/"cross_product", or
///   "rsr"/"sandwich"; "" replays the fit's own (the model file's `[fit_options]`, then
///   the call's `step_settings`), with its explicit-or-defaulted flag (ferx-r #659).
/// @param step_settings_keys,step_settings_values The covariance step's own settings
///   the fit's call gave it, as `settings` key / value strings: only
///   `covariance_method`, `fd_hessian_step`, `analytic_cov_hessian` and `cov_inner_tol`.
///   `run_covariance` takes these from its caller, not from the fit, so the replay
///   starts from the model file's `[fit_options]` values and applies these over them,
///   as the fit did, through ferx-core's `apply_fit_option`.
/// @param threads Worker threads the step runs on: `0` the engine default, `n > 0`
///   pinned. `ferx_covariance()` passes the fit's `n_threads_used` unless told otherwise
///   (ferx-r #527).
/// @param verbose When TRUE, the engine prints progress to stderr.
/// @return A list: `bundle`, the new fit's bytes, `covariance_method_requested`, the
///   estimator this replay asked for, and `covariance_method_source`, where that
///   request came from: "argument", "call_settings", "model_file" or "default" (#659).
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_covariance(
    bundle: Raw,
    model_path: &str,
    data_path: &str,
    scoring_settings: Robj,
    option_keys: Vec<String>,
    option_values: Vec<String>,
    covariance_method: &str,
    step_settings_keys: Vec<String>,
    step_settings_values: Vec<String>,
    threads: i32,
    verbose: bool,
) -> List {
    entry(move || {
        let bytes = bundle.as_slice();
        let read = read_bundle_fit(bytes)?;
        let mut fit = read.fit.clone();
        // Hash-checked before anything else, as in `ferx_rust_sir`.
        let src = read_fit_model(
            "ferx_covariance",
            model_path,
            fit.model_hash.as_deref().unwrap_or_default(),
        )?;
        check_step_fit("ferx_covariance", &fit, &src.parsed.model)?;
        fit.model_path = Some(model_path.to_string());
        fit.data_path = Some(data_path.to_string());
        if !scoring_settings.is_null() {
            fit.scoring_settings = scoring_settings_from_r(
                "ferx_covariance",
                "scoring_settings",
                &scoring_settings,
            )?;
        }

        let mut opts = FitOptions::default();
        // run_covariance_step is ignored by run_covariance (calling it *is* the
        // request); set it anyway for clarity.
        opts.run_covariance_step = true;
        opts.interaction = fit.interaction;
        opts.verbose = verbose;
        // The step's own settings, which `run_covariance` takes from its caller:
        // first the model file's `[fit_options]` (the hash-checked file the fit
        // read, so a bundle ferx-core wrote gets them too), then the call's
        // overrides, the precedence `ferx_rust_fit` gives them.
        let file = &src.parsed.fit_options;
        // The estimator with its `_set` flag: a defaulted `r` is routed onto
        // the cross-product above `COV_HESSIAN_MAX_DIM` free parameters on the
        // FD stencil, an explicit one is not, so the replay asks exactly as the
        // fit did (ferx-r #659).
        opts.covariance_method = file.covariance_method;
        opts.covariance_method_set = file.covariance_method_set;
        opts.fd_hessian_step = file.fd_hessian_step;
        opts.fd_hessian_step_set = file.fd_hessian_step_set;
        opts.analytic_cov_hessian = file.analytic_cov_hessian;
        opts.cov_inner_tol = file.cov_inner_tol;
        let mut method_source = if file.covariance_method_set { "model_file" } else { "default" };
        apply_option_strings(
            &mut opts,
            "ferx_covariance",
            "the fit's",
            &COVARIANCE_STEP_KEYS,
            &step_settings_keys,
            &step_settings_values,
        )?;
        // An explicit argument on a fit that records no scoring settings, which no
        // record can override (ferx-core #3579).
        apply_option_strings(
            &mut opts,
            "ferx_covariance",
            "the argument",
            &COVARIANCE_ARGUMENT_KEYS,
            &option_keys,
            &option_values,
        )?;
        if step_settings_keys.iter().any(|k| k == "covariance_method") {
            method_source = "call_settings";
        }
        // `ferx_covariance(covariance_method =)` overrides the fit's; "" keeps it.
        if !covariance_method.is_empty() {
            ferx_core::parser::model_parser::apply_fit_option(
                &mut opts,
                "covariance_method",
                covariance_method,
            )
            .map_err(|e| format!("ferx_covariance: {e}"))?;
            method_source = "argument";
        }
        let method_requested = opts.covariance_method.label();
        let (step_threads, n_threads_used) = posthoc_step_threads(threads);
        opts.threads = step_threads;

        // None for model and population: core re-parses and re-reads from the paths,
        // which is what fires the integrity check.
        let mut new_fit = ferx_core::run_covariance(&fit, None, None, &opts)
            .map_err(|e| engine_refusal("ferx_covariance: ", e))?;
        new_fit.n_threads_used = n_threads_used as usize;
        new_fit.scoring_settings = read.fit.scoring_settings.clone();
        Ok(list!(
            bundle = Raw::from_bytes(&rewritten_bundle(&new_fit, &read)?),
            covariance_method_requested = method_requested,
            covariance_method_source = method_source
        ))
    })
}

/// The reader settings a fit was read with that its model file does not state
/// (ferx-r #462): the data-selection clauses its exclusions show as fired, and
/// a call-time `iov_column`.
///
/// A fit made before fits recorded their reader settings is re-read by
/// `ferx_covariance()` / `ferx_sir()` / `ferx_calc_npde()` with the model
/// file's reader settings only, so a selection passed through `ferx_fit(
/// ignore =, accept =, ignore_ids =)`, or an `iov_column` passed through
/// `settings =`, is silently lost. The fit's exclusion record names every clause
/// that removed a row, in the reader's own `"ignore: <source>"` / `"accept:
/// <source>"` / `"ignore_subjects: <ID>"` spelling; the file's clauses are
/// labelled through the same parse (`FilterClause::parse`), so spacing and
/// quoting cannot make a stated clause look unstated. An `iov_column` that
/// differs from the file's (case-insensitively, as the reader matches columns)
/// is returned as `"iov_column: <column>"`.
///
/// The file is read once and checked against `model_hash` (non-empty) by
/// `read_fit_model`, so an edited, unreadable or unparseable file is refused
/// here with core's own text: `ferx_calc_npde()`, which has no hash check of its
/// own, must not run the comparison against the wrong file (ferx-r #526 review
/// 1, 9). A `model =` override passes `""`: there is no recorded hash for it.
///
/// @param entry_point The R entry point, opening every refusal.
/// @param model_path The model file the step reads.
/// @param model_hash `fit$model_hash` for the fit's own file; "" for none.
/// @param fired_ignore `fit$exclusions$fired_ignore`.
/// @param fired_accept `fit$exclusions$fired_accept`.
/// The labels alone over-refuse (ferx-r #530 gap 2): the reader credits a
/// dropped row to the first clause that matches it (`ignore_subjects`, then
/// `ignore`, then `accept`), so a call-time `ignore = "TIME > 200"` on a file
/// stating `accept = TIME < 120` is named even though it removed nothing the
/// file would not. So when the labels name something and the fit carries a
/// population fingerprint, the data file is read the way the step will read it
/// (the model file's reader settings) and verified against it: the same
/// population, by the engine's own record-for-record check, means the step
/// scores the fit's rows, and nothing is returned. A read that fails, a
/// mismatch, or a fingerprint of another encoding (verified with a note: it
/// cannot be compared) leaves the labels standing, so the refusal names the
/// clause rather than the engine's `E_POPULATION_MISMATCH`.
///
/// @param entry_point The R entry point, opening every refusal.
/// @param model_path The model file the step reads.
/// @param model_hash `fit$model_hash` for the fit's own file; "" for none.
/// @param fired_ignore `fit$exclusions$fired_ignore`.
/// @param fired_accept `fit$exclusions$fired_accept`.
/// @param call_iov_column `fit$call_settings$iov_column`; "" when not passed.
/// @param data_path The data file the step reads; "" with no fingerprint.
/// @param population_fingerprint `fit$population_fingerprint` when the step
///   reads the fit's own model and data; "" otherwise, or when it records none.
/// @param fit_bindings The fit's data-derived bindings
///   (`.ferx_fit_binding_args(fit)$fit_bindings`), bound onto the re-read data
///   before it is compared; an empty list with no fingerprint.
/// @return Character vector of the settings the file does not state.
/// @export
#[extendr]
fn ferx_rust_unstated_selection(
    entry_point: &str,
    model_path: &str,
    model_hash: &str,
    fired_ignore: Vec<String>,
    fired_accept: Vec<String>,
    call_iov_column: &str,
    data_path: &str,
    population_fingerprint: &str,
    fit_bindings: List,
) -> Vec<String> {
    entry(move || {
        let mut source = read_fit_model(entry_point, model_path, model_hash)?;
        let opts = &source.parsed.fit_options;
        let (ignore, accept, ignore_subjects) = data_selection_sources(opts);
        let prefixed = |prefix: &str, v: Vec<String>| -> Vec<String> {
            v.into_iter().map(|s| format!("{prefix}: {s}")).collect()
        };
        let mut stated = prefixed("ignore", ignore);
        stated.extend(prefixed("accept", accept));
        // Stored bare, and matched by the reader verbatim against the data's ID.
        stated.extend(prefixed("ignore_subjects", ignore_subjects));
        let mut unstated: Vec<String> = fired_ignore
            .into_iter()
            .chain(fired_accept)
            .filter(|f| !stated.contains(f))
            .collect();
        let file_iov = opts.iov_column.as_deref();
        if !call_iov_column.is_empty()
            && !file_iov.is_some_and(|c| c.eq_ignore_ascii_case(call_iov_column))
        {
            unstated.push(format!("iov_column: {call_iov_column}"));
        }
        if unstated.is_empty() || population_fingerprint.is_empty() || data_path.is_empty() {
            return Ok(unstated);
        }
        let fp: ferx_core::PopulationFingerprint = serde_json::from_str(population_fingerprint)
            .map_err(|e| format!("{entry_point}: `fit$population_fingerprint`: {e}"))?;
        let fitted = fit_bindings_from_r(&fit_bindings)?;
        if same_population_as_file_reads(&mut source, data_path, &fitted, &fp) {
            return Ok(Vec::new());
        }
        Ok(unstated)
    })
}

/// Whether `data_path`, read with the model file's own reader settings, is the
/// population `fp` records: the read a post-hoc step makes of a fit that records
/// no reader settings (ferx-r #530). `false` for a read that fails, a population
/// that differs, and a fingerprint of another encoding, which `verify` passes with
/// a note because it cannot compare it.
///
/// The population is bound with the fit's own data-derived bindings first, as
/// `run_covariance` / `run_sir` / `ferx_calc_npde()` bind theirs before they
/// verify: a level-block (`theta NAME[...]`) fit's fingerprint holds the level
/// index columns binding writes, which a raw read lacks, so an unbound read never
/// matches (`E_THETA_LEVELS_DATA_UNBOUND`, #530 review 1). A binding the fit's
/// bindings cannot make reads as `false`, and the caller refuses on the labels.
fn same_population_as_file_reads(
    source: &mut ferx_core::ModelSource,
    data_path: &str,
    fitted: &DataBindings,
    fp: &ferx_core::PopulationFingerprint,
) -> bool {
    let settings = ferx_core::api::ReaderSettings::from_parsed(&source.parsed);
    let mut population =
        match ferx_core::api::read_population_with(&source.parsed.model, &settings, data_path) {
            Ok((population, _)) => population,
            Err(_) => return false,
        };
    if refuse_unbound_levels(&source.parsed, fitted).is_err()
        || ferx_core::api::bind_from_fit(&mut source.parsed, &source.text, &mut population, fitted)
            .is_err()
    {
        return false;
    }
    matches!(fp.verify(&source.parsed.model, &population), Ok(notes) if notes.is_empty())
}

/// A JSON-carried fit field (`fit$reader_settings`, `fit$population_fingerprint`)
/// in the engine's own spelling: read into its engine type and written back by
/// serde. `ferx_load_fit()` re-serialises the field from the parsed wire, which
/// spells numbers its own way (`[0, 1]` for serde's `[0.0, 1.0]`); this makes
/// the loaded string the one the fit carried (ferx-r #526 review 2). A field
/// that is not the type is refused by name.
///
/// @param field `"reader_settings"` or `"population_fingerprint"`.
/// @param json The field as JSON.
/// @return The field as the engine writes it.
/// @export
#[extendr]
fn ferx_rust_fit_json_canonical(field: &str, json: &str) -> String {
    entry(move || {
        let bad = |e: serde_json::Error| format!("`fit${field}`: {e}");
        match field {
            "reader_settings" => {
                let v: ferx_core::api::ReaderSettings = serde_json::from_str(json).map_err(bad)?;
                serde_json::to_string(&v).map_err(bad)
            }
            "population_fingerprint" => {
                let v: ferx_core::types::PopulationFingerprint =
                    serde_json::from_str(json).map_err(bad)?;
                serde_json::to_string(&v).map_err(bad)
            }
            _ => Err(format!("unknown JSON fit field `{field}`")),
        }
    })
}

/// Prepare a FREM (Full Random Effects Model) dataset and model file.
///
/// Transforms a base model + dataset into a FREM model that treats covariates
/// as additional dependent variables. The covariance structure of an extended
/// omega matrix captures covariate-parameter relationships implicitly.
///
/// @param model_path Path to base .ferx model file
/// @param data_path Path to NONMEM-format CSV
/// @param covariates Character vector of covariate column names
/// @param categorical_covariates Character vector of categorical covariate
///   names (subset of `covariates`). These are binarized (one-hot encoded)
///   before FREM transformation. Pass an empty vector if none.
/// @param output_model_path Optional path for the output .ferx model file.
///   If empty, defaults to `<model_dir>/<model_stem>_frem.ferx`.
/// @param output_data_path Optional path for the output CSV file.
///   If empty, defaults to `<model_dir>/<model_stem>_frem_data.csv`.
/// @param fit_theta_names Theta names from a prior fit of the base model, used
///   to seed the generated FREM model's theta inits (issue #239). Empty vector
///   when no fit was supplied.
/// @param fit_theta_values Theta values, parallel to `fit_theta_names`.
/// @param fit_eta_names Eta names from a prior fit, parallel to the rows/cols
///   of `fit_omega_flat`. Empty vector when no fit was supplied.
/// @param fit_omega_flat Fitted omega matrix, row-major flattened.
/// @param fit_omega_dim Number of rows/cols of the fitted omega matrix (0 when
///   no fit was supplied).
/// @return Named list with model_path, data_path, covariate_means,
///   covariate_variances, fremtype_map, n_total_etas
/// @export
#[extendr]
fn ferx_rust_prepare_frem(
    model_path: &str,
    data_path: &str,
    covariates: Vec<String>,
    categorical_covariates: Vec<String>,
    output_model_path: &str,
    output_data_path: &str,
    fit_theta_names: Vec<String>,
    fit_theta_values: Vec<f64>,
    fit_eta_names: Vec<String>,
    fit_omega_flat: Vec<f64>,
    fit_omega_dim: i32,
) -> List {
    entry(move || {
        let cat_opt: Option<Vec<String>> = if categorical_covariates.is_empty() {
            None
        } else {
            Some(categorical_covariates)
        };
        let out_model: Option<&Path> = if output_model_path.is_empty() {
            None
        } else {
            Some(Path::new(output_model_path))
        };
        let out_data: Option<&Path> = if output_data_path.is_empty() {
            None
        } else {
            Some(Path::new(output_data_path))
        };

        // Seed values from a prior fit of the base model (issue #239). Absent
        // when the R caller passed `fit = NULL`, in which case both name vectors
        // are empty and the generated model keeps the base model's declared inits.
        let fit_init: Option<ferx_core::FremFitInit> =
            if fit_theta_names.is_empty() && fit_eta_names.is_empty() {
                None
            } else {
                let dim = fit_omega_dim.max(0) as usize;
                let omega = DMatrix::from_row_slice(dim, dim, &fit_omega_flat);
                Some(ferx_core::FremFitInit {
                    theta: fit_theta_names.into_iter().zip(fit_theta_values).collect(),
                    eta_names: fit_eta_names,
                    omega,
                })
            };

        let result = match ferx_core::prepare_frem(
            Path::new(model_path),
            Path::new(data_path),
            &covariates,
            cat_opt.as_deref(),
            out_model,
            out_data,
            None, // missing value indicator (default: -99)
            fit_init.as_ref(),
        ) {
            Ok(r) => r,
            Err(e) => return Err(format!("Error in prepare_frem: {e}")),
        };

        let mean_names: Vec<String> = result.covariate_means.iter().map(|(n, _)| n.clone()).collect();
        let mean_vals: Vec<f64> = result.covariate_means.iter().map(|(_, v)| *v).collect();
        let var_names: Vec<String> = result.covariate_variances.iter().map(|(n, _)| n.clone()).collect();
        let var_vals: Vec<f64> = result.covariate_variances.iter().map(|(_, v)| *v).collect();
        let ft_names: Vec<String> = result.fremtype_map.iter().map(|(n, _)| n.clone()).collect();
        let ft_vals: Vec<i32> = result.fremtype_map.iter().map(|(_, v)| *v as i32).collect();

        let warnings: Vec<String> = result.warnings.clone();

        Ok(list!(
            model_path = result.model_path.to_string_lossy().to_string(),
            data_path = result.data_path.to_string_lossy().to_string(),
            covariate_mean_names = mean_names,
            covariate_mean_values = mean_vals,
            covariate_var_names = var_names,
            covariate_var_values = var_vals,
            fremtype_names = ft_names,
            fremtype_values = ft_vals,
            n_total_etas = result.n_total_etas as i32,
            warnings = warnings
        ))
    })
}

/// Export a fitted DCM as a plain population PK model (ferx-r #344, ferx-core
/// #1331): every `[covariate_nn]` block of the model written out as ordinary
/// `[individual_parameters]` equations at the fitted weights.
///
/// Two entry points into `ferx_core::nn::export`, picked by `from_fit`:
///
/// - `from_fit = TRUE`: `export_dcm_from_fit`, which checks the model is the
///   fit's own (against `fit_model_text`) and writes every other estimate too.
///   R holds no `FitResult`, so one is rebuilt here from the R fit's pieces.
///   Its template is the model with the networks written out as FIXed weight
///   thetas, not the model itself: that text parses in every build, where a
///   `[covariate_nn]` block parses only with the `nn` feature, and it declares
///   the same omega / sigma / kappa / residual correlations, which are all the
///   export reads from the template. The names come from the R fit.
/// - `from_fit = FALSE`: `export_dcm_as_analytic`, the network weights alone
///   (looked up by name in `theta_names` / `theta`), every other value as the
///   model declares it. Reads no fit and checks nothing against one.
///
/// The exported text is written to `output_model_path`.
///
/// @param model_path Path to the DCM .ferx model file
/// @param output_model_path Path the exported .ferx is written to
/// @param weight_form "literal" (weights inlined) or "fixed_theta"
/// @param network_only Keep every non-network value at the model's own
/// @param from_fit Whether the fit pieces below describe a fit to check against
/// @param fit_model_text The fit's `model_text` ("" when `from_fit` is FALSE)
/// @param theta_names,theta The full theta vector, network weights included
/// @param omega_flat,omega_dim,eta_names Fitted omega, row-major
/// @param sigma,sigma_names Fitted sigma (SDs)
/// @param omega_iov_flat,omega_iov_dim,kappa_names Fitted kappa covariance
/// @param residual_rho,residual_rho_pairs Fitted residual correlations
/// @return Named list with model_path
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_export_dcm(
    model_path: &str,
    output_model_path: &str,
    weight_form: &str,
    network_only: bool,
    from_fit: bool,
    fit_model_text: &str,
    theta_names: Vec<String>,
    theta: Vec<f64>,
    omega_flat: Vec<f64>,
    omega_dim: i32,
    eta_names: Vec<String>,
    sigma: Vec<f64>,
    sigma_names: Vec<String>,
    omega_iov_flat: Vec<f64>,
    omega_iov_dim: i32,
    kappa_names: Vec<String>,
    residual_rho: Vec<f64>,
    residual_rho_pairs: Vec<i32>,
) -> List {
    entry(move || {
        use ferx_core::nn::export::{
            export_dcm_as_analytic, export_dcm_from_fit, DcmExportOptions, DcmWeightForm,
        };
        let mut opts = DcmExportOptions::default();
        opts.weight_form = match weight_form {
            "literal" => DcmWeightForm::Literal,
            "fixed_theta" => DcmWeightForm::FixedTheta,
            other => {
                return Err(format!(
                    "Error exporting DCM: unknown weight form `{other}` \
                     (expected \"literal\" or \"fixed_theta\")"
                ))
            }
        };
        opts.network_only = network_only;
        let model_text = std::fs::read_to_string(model_path)
            .map_err(|e| format!("Error reading model file {model_path}: {e}"))?;

        let exported = if from_fit {
            let mut stage_opts = DcmExportOptions::default();
            stage_opts.weight_form = DcmWeightForm::FixedTheta;
            stage_opts.network_only = true;
            let stage = export_dcm_as_analytic(&model_text, &theta_names, &theta, &stage_opts)
                .map_err(|e| format!("Error exporting DCM: {e}"))?;
            let template = ferx_core::parse_model_string(&stage)
                .map_err(|e| format!("Error exporting DCM: {e}"))?;
            let d = omega_dim.max(0) as usize;
            if omega_flat.len() != d * d {
                return Err(format!(
                    "Error exporting DCM: omega_flat length {} does not match dim²={}",
                    omega_flat.len(),
                    d * d
                ));
            }
            let mut fit = default_fit_result(
                &template,
                theta,
                DMatrix::from_row_slice(d, d, &omega_flat),
                sigma,
                omega_iov_from_fit(&template, &omega_iov_flat, omega_iov_dim)?.map(|m| m.matrix),
                None,
                None,
                residual_correlations_from_fit(&template, &residual_rho, &residual_rho_pairs)
                    .map_err(|e| format!("Error exporting DCM: {e}"))?,
                None,
                None,
            );
            // The fit's own names: the template declares the weights where the
            // export puts them, which need not be the fit's order.
            fit.theta_names = theta_names;
            if !eta_names.is_empty() {
                fit.eta_names = eta_names;
            }
            if !sigma_names.is_empty() {
                fit.sigma_names = sigma_names;
            }
            if !kappa_names.is_empty() {
                fit.kappa_names = kappa_names;
            }
            fit.model_text = (!fit_model_text.is_empty()).then(|| fit_model_text.to_string());
            export_dcm_from_fit(&model_text, &fit, &opts)
        } else {
            export_dcm_as_analytic(&model_text, &theta_names, &theta, &opts)
        }
        .map_err(|e| format!("Error exporting DCM: {e}"))?;

        std::fs::write(output_model_path, exported)
            .map_err(|e| format!("Error writing {output_model_path}: {e}"))?;
        Ok(list!(model_path = output_model_path))
    })
}

// ---------------------------------------------------------------------------
//  Bootstrap (ferx-tools)
// ---------------------------------------------------------------------------
//
// The non-parametric case bootstrap lives in `ferx-tools`, the sibling crate of
// `ferx-core` in the same workspace (ferx-core #1114 / #1140). This glue is
// deliberately thin: the percentile estimator, the exclusion filters, the
// parameter naming and PsN's `-sample_size` syntax are all the tool's, so the R
// side neither re-derives nor re-parses any of them.

use ferx_tools::bootstrap::{
    output as bootstrap_output, resummarize, run_bootstrap, run_bootstrap_with_progress,
    BootstrapEvent, BootstrapOptions, BootstrapResult, BootstrapSummary, SampleSize,
};

/// Draw one progress event by calling the R function the wrapper passed in.
///
/// The R side sees `progress(stage, completed, total, base_fit, sample, ofv,
/// outcome, skipped, fresh)`, with `stage` one of `"started"`, `"base_done"`,
/// `"replicate"`, `"dofv"` or `"finished"` - a string rather than an integer
/// code so that the R handler reads as what it does. `Started` carries the
/// run's size, so it arrives as `completed = <reused>`, `total = <replicates
/// still to fit>`.
///
/// `sample`, `ofv`, `outcome` and `skipped` are the replicate's own record
/// (ferx-core #2512): its index, its OFV (the delta-OFV on a `"dofv"` event),
/// how its fit ended and the exclusion filter that leaves it out of the
/// summary - `NA` / `""` where the event has none. `fresh` is `FALSE` on a
/// redelivery of an event already drawn: the bar handler redraws on it, the
/// line handler (#677) must not print the line twice.
fn bootstrap_draw_progress(callback: &Function, event: BootstrapEvent, fresh: bool) {
    let na_int = i32::MIN; // R's NA_integer_
    let (stage, completed, total, base_fit, sample, ofv, outcome, skipped) = match event {
        BootstrapEvent::Started {
            replicates,
            reused,
            base_fit,
        } => ("started", reused, replicates, base_fit, na_int, None, "", ""),
        BootstrapEvent::BaseFitDone => ("base_done", 0, 0, false, na_int, None, "", ""),
        BootstrapEvent::ReplicateDone {
            completed,
            total,
            sample,
            ofv,
            outcome,
            skipped,
        } => (
            "replicate",
            completed,
            total,
            false,
            sample as i32,
            ofv,
            outcome.label(),
            skipped.unwrap_or(""),
        ),
        BootstrapEvent::DeltaOfvDone {
            completed,
            total,
            sample,
            dofv,
        } => ("dofv", completed, total, false, sample as i32, dofv, "", ""),
        BootstrapEvent::Finished => ("finished", 0, 0, false, na_int, None, "", ""),
        // The enum is #[non_exhaustive].
        _ => return,
    };
    let sample = if sample == na_int {
        Robj::from(Rint::na())
    } else {
        Robj::from(sample)
    };
    let ofv = ofv
        .filter(|v| v.is_finite())
        .map(Robj::from)
        .unwrap_or_else(|| Robj::from(Rfloat::na()));
    // `Function::call` goes through `R_tryEval`, so an error in the handler
    // comes back as an `Err` rather than a longjmp out of a frame that still
    // owns a running worker thread. Dropping it is deliberate: a bootstrap that
    // may have taken hours must not be lost to a progress bar.
    //
    // `R_tryEval` establishes a top-level context, so it also *consumes* a
    // pending user interrupt and reports it here as that same dropped `Err`.
    // That is why the caller tests for an interrupt at the top of every tick,
    // *before* drawing: the window in which a Ctrl-C can still be swallowed is
    // then the handler call itself - microseconds against the redraw interval -
    // and the next press lands.
    let _ = callback.call(pairlist!(
        stage,
        completed as i32,
        total as i32,
        base_fit,
        sample,
        ofv,
        outcome,
        skipped,
        fresh
    ));
}

/// How often the watched path repaints the bar, in milliseconds. It is also the
/// interval at which that path services R interrupts; a bar repainted at
/// `POLL_MS` would flicker for no gain, and 150 ms is well inside what reads as
/// instant for a Ctrl-C.
const REDRAW_MS: u64 = 150;

/// Run the bootstrap on a worker thread while this thread polls for Ctrl-C.
///
/// The unwatched counterpart of [`run_bootstrap_reporting`], and the same shape
/// as the fit path at the top of this file (#315): nothing services R interrupts
/// while the main thread is inside `.Call`, so the run moves to a scoped thread
/// and the R thread waits on a channel with a timeout, flipping `cancel`
/// whenever an interrupt is pending. The flag reaches every replicate through
/// the model's `fit_options`, so the in-flight fits unwind on their own.
///
/// The worker signals on the channel rather than being polled with
/// `is_finished()`, so `POLL_MS` bounds interrupt latency and not the wall time
/// of the call - the same reason it is a channel in `ferx_rust_fit`.
fn run_bootstrap_cancellable(
    prepared: &ferx_core::PreparedRun,
    options: &BootstrapOptions,
    cancel: &CancelFlag,
) -> std::result::Result<BootstrapResult, String> {
    std::thread::scope(|scope| {
        let (done_tx, done_rx) = std::sync::mpsc::channel::<()>();
        let worker = scope.spawn(move || {
            let r = run_bootstrap(prepared, options);
            // Ignore send errors: the receiver is only dropped after the worker
            // has already reported.
            let _ = done_tx.send(());
            r
        });

        loop {
            match done_rx.recv_timeout(std::time::Duration::from_millis(POLL_MS)) {
                // Done, or the sender was dropped on a panic - `join` below
                // says which.
                Ok(()) | Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => break,
                Err(std::sync::mpsc::RecvTimeoutError::Timeout) => {
                    if pending_interrupt() {
                        cancel.cancel();
                    }
                }
            }
        }

        match worker.join() {
            // `map_err(to_string)` compiles whether `run_bootstrap` reports a
            // bare `String` or ferx-core's typed `BootstrapError` (#1161) -
            // the compat the doc comment above promises.
            Ok(result) => result.map_err(|e| e.to_string()),
            Err(_) => Err("the bootstrap panicked".to_string()),
        }
    })
}

/// Run the bootstrap on a worker thread while this thread draws its progress.
///
/// R is single-threaded and may only be touched from the thread that entered
/// `.Call`, while the replicates finish on a Rayon pool - so an event cannot be
/// forwarded from where it is produced. The fit runs on a scoped thread
/// instead, and the R thread polls the events queued since its last tick and
/// hands each to the R handler, in order. The fits never wait on the drawing:
/// the sink only appends to a queue under a lock held for a push.
///
/// The poll is a redraw timer, not a sampling rate. Each event is drawn once
/// (#677: a line per replicate needs every one), and a tick with nothing new
/// redelivers the latest, marked stale - calling the handler on a timer rather
/// than only on change is what lets a `cli` spinner animate through a long
/// base fit.
///
/// The same tick services R interrupts, flipping `cancel` as soon as one is
/// pending - which is what makes a watched run Ctrl-C-able too (#315). The check
/// comes *before* the redraw because the redraw consumes a pending interrupt;
/// see [`bootstrap_draw_progress`].
///
/// The error is flattened to a `String` at both call sites rather than carried
/// as ferx-core's `BootstrapError`: R gets one condition either way, and
/// `to_string()` compiles against the pinned ferx-core as well as against the
/// one that introduced the typed error, so this file does not have to land in
/// lockstep with a ferx-core bump.
fn run_bootstrap_reporting(
    prepared: &ferx_core::PreparedRun,
    options: &BootstrapOptions,
    callback: &Function,
    cancel: &CancelFlag,
) -> std::result::Result<BootstrapResult, String> {
    // Every event is queued, and the latest is also kept apart. A tick draws
    // the queue in order - each replicate once, which the line renderer
    // (#677) needs: a coalesced stream would drop the records of fits that
    // finished between two ticks. A tick with nothing new redelivers the
    // latest instead, marked stale, which is what keeps a `cli` spinner
    // animating through a long base fit.
    struct Slots {
        queue: Vec<BootstrapEvent>,
        latest: Option<BootstrapEvent>,
    }
    let slots = std::sync::Mutex::new(Slots {
        queue: Vec::new(),
        latest: None,
    });
    let sink = |event: BootstrapEvent| {
        if let Ok(mut s) = slots.lock() {
            s.queue.push(event);
            s.latest = Some(event);
        }
    };
    let draw = |final_tick: bool| {
        let (queue, latest) = match slots.lock() {
            Ok(mut s) => (std::mem::take(&mut s.queue), s.latest),
            Err(_) => return,
        };
        if !queue.is_empty() {
            for event in queue {
                bootstrap_draw_progress(callback, event, true);
            }
        } else if !final_tick {
            if let Some(event) = latest {
                bootstrap_draw_progress(callback, event, false);
            }
        }
    };

    std::thread::scope(|scope| {
        let worker = scope.spawn(|| {
            run_bootstrap_with_progress(prepared, options, Some(&sink)).map_err(|e| e.to_string())
        });
        while !worker.is_finished() {
            std::thread::sleep(std::time::Duration::from_millis(REDRAW_MS));
            if pending_interrupt() {
                cancel.cancel();
            }
            draw(false);
        }
        // The last events can land inside the final sleep, and they include
        // the one that clears the bar.
        draw(true);
        match worker.join() {
            // `map_err(to_string)` compiles whether `run_bootstrap` reports a
            // bare `String` or ferx-core's typed `BootstrapError` (#1161) -
            // the compat the doc comment above promises.
            Ok(result) => result.map_err(|e| e.to_string()),
            Err(_) => Err("the bootstrap panicked".to_string()),
        }
    })
}

/// Turn the `(names, values)` pair the R wrapper sends into a [`SampleSize`].
///
/// R has no natural spelling for PsN's `1001=>12,1002=>24`, so `sample_size` is
/// an R named numeric vector on that side. The string is assembled here and
/// handed to `SampleSize::parse`, so the tool keeps the one parser (#1144).
///
/// * both empty            -> `SampleSize::Original`
/// * one unnamed value     -> `SampleSize::Total`
/// * names present         -> `SampleSize::PerStratum`
fn sample_size_from_r(keys: &[String], values: &[f64]) -> std::result::Result<SampleSize, String> {
    if values.is_empty() {
        return Ok(SampleSize::Original);
    }
    // 0 is not merely degenerate: it reaches the engine as `SampleSize::Total(0)`
    // and every replicate then draws no subjects, surfacing as a fit failure
    // rather than as the argument error it is.
    let as_count = |v: f64| -> std::result::Result<usize, String> {
        if !v.is_finite() || v < 1.0 || v.fract() != 0.0 {
            return Err(format!(
                "sample_size must be whole numbers >= 1, got {v}"
            ));
        }
        Ok(v as usize)
    };
    if keys.is_empty() {
        if values.len() != 1 {
            return Err(
                "sample_size: an unnamed vector must be a single number; use a named vector \
                 (c(`1001` = 12, `1002` = 24)) for per-stratum counts"
                    .to_string(),
            );
        }
        return SampleSize::parse(&as_count(values[0])?.to_string());
    }
    if keys.len() != values.len() {
        return Err("sample_size: every element must be named, or none".to_string());
    }
    let spec = keys
        .iter()
        .zip(values.iter())
        .map(|(k, v)| Ok(format!("{}=>{}", k.trim(), as_count(*v)?)))
        .collect::<std::result::Result<Vec<_>, String>>()?
        .join(",");
    SampleSize::parse(&spec)
}

/// Assemble the options both entry points share. `directory` and `stratify_on`
/// use `""` for "unset" because extendr has no `Option<&str>`.
#[allow(clippy::too_many_arguments)]
fn bootstrap_options_from_r(
    samples: i32,
    seed: f64,
    sample_size_keys: Vec<String>,
    sample_size_values: Vec<f64>,
    stratify_on: &str,
    update_inits: bool,
    run_base_model: bool,
    keep_covariance: bool,
    threads: i32,
    skip_minimization_terminated: bool,
    skip_estimate_near_boundary: bool,
    skip_covariance_step_terminated: bool,
    skip_with_covstep_warnings: bool,
    dofv: bool,
    directory: &str,
    confidence_level: f64,
    resume: bool,
    retry_failed: bool,
) -> std::result::Result<BootstrapOptions, String> {
    if !(seed.is_finite() && seed >= 0.0) {
        return Err(format!("seed must be a non-negative whole number, got {seed}"));
    }
    Ok(BootstrapOptions {
        samples: samples.max(0) as usize,
        seed: seed as u64,
        sample_size: sample_size_from_r(&sample_size_keys, &sample_size_values)?,
        stratify_on: (!stratify_on.is_empty()).then(|| stratify_on.to_string()),
        update_inits,
        run_base_model,
        keep_covariance,
        threads: (threads > 0).then(|| threads as usize),
        skip_minimization_terminated,
        skip_estimate_near_boundary,
        skip_covariance_step_terminated,
        skip_with_covstep_warnings,
        dofv,
        directory: (!directory.is_empty()).then(|| std::path::PathBuf::from(directory)),
        confidence_level,
        // The engine validates both (a resume needs a directory, a retry
        // needs a resume), and `ferx_bootstrap()` checks them again on the R
        // side so the message can name the R argument rather than the CLI flag.
        resume,
        retry_failed,
        // Everything else the R entry points do not expose keeps its default -
        // `cancel` (ferx-core #1161), which needs the fit moved off the R main
        // thread before R can set it (#315). Spelling the rest with `..` also
        // keeps a future field from being a compile error here.
        ..BootstrapOptions::default()
    })
}

/// `bootstrap_results.csv` as a data frame: one row per parameter.
///
/// Both intervals are carried side by side, as `ParameterSummary` reports them
/// - the percentile interval is the bootstrap's own, `*_normal` is the
/// normal-approximation one built from the bootstrap standard error, and their
/// disagreement is the point.
fn bootstrap_parameters_df(summary: &BootstrapSummary) -> Robj {
    let n = summary.parameters.len();
    let names: Vec<String> = summary.parameters.iter().map(|p| p.name.clone()).collect();
    let opt_col = |f: &dyn Fn(&ferx_tools::bootstrap::ParameterSummary) -> Option<f64>| -> Robj {
        let col: Doubles = summary
            .parameters
            .iter()
            .map(|p| match f(p) {
                Some(v) if !v.is_nan() => Rfloat::from(v),
                _ => Rfloat::na(),
            })
            .collect();
        col.into()
    };
    finish_df(
        vec![
            ("parameter", names.into()),
            ("original", opt_col(&|p| p.original)),
            ("mean", opt_col(&|p| Some(p.mean))),
            ("bias", opt_col(&|p| p.bias)),
            ("standard_error", opt_col(&|p| Some(p.standard_error))),
            ("median", opt_col(&|p| Some(p.median))),
            ("ci_lower", opt_col(&|p| p.ci_percentile.map(|(lo, _)| lo))),
            ("ci_upper", opt_col(&|p| p.ci_percentile.map(|(_, hi)| hi))),
            (
                "ci_lower_normal",
                opt_col(&|p| p.ci_standard_error.map(|(lo, _)| lo)),
            ),
            (
                "ci_upper_normal",
                opt_col(&|p| p.ci_standard_error.map(|(_, hi)| hi)),
            ),
        ],
        n,
    )
}

/// `raw_results.csv` as a data frame: one row per fit, the original dataset
/// first (`sample = 0`).
///
/// This is what makes an R-side re-summarisation or a custom filter possible,
/// so it carries the termination diagnostics the exclusion filters read - not
/// just the estimates.
fn bootstrap_raw_df(result: &BootstrapResult, options: &BootstrapOptions) -> Robj {
    let rows: Vec<&ferx_tools::bootstrap::ReplicateResult> =
        result.original.iter().chain(result.replicates.iter()).collect();
    let n = rows.len();
    let n_params = result.parameter_names.len();

    let num_col = |vals: Vec<Option<f64>>| -> Robj {
        let col: Doubles = vals
            .into_iter()
            .map(|v| match v {
                Some(v) if !v.is_nan() => Rfloat::from(v),
                _ => Rfloat::na(),
            })
            .collect();
        col.into()
    };

    // Column names are owned here so `finish_df`'s `&str` keys stay valid.
    let se_names: Vec<String> = result
        .parameter_names
        .iter()
        .map(|n| format!("se_{n}"))
        .collect();

    let mut pairs: Vec<(&str, Robj)> = vec![
        (
            "sample",
            rows.iter().map(|r| r.index as i32).collect::<Vec<i32>>().into(),
        ),
        (
            "minimization_successful",
            rows.iter().map(|r| r.converged).collect::<Vec<bool>>().into(),
        ),
        (
            "estimate_near_boundary",
            rows.iter()
                .map(|r| r.estimate_near_boundary)
                .collect::<Vec<bool>>()
                .into(),
        ),
        (
            "covariance_step_successful",
            rows.iter()
                .map(|r| r.covariance_step_successful)
                .collect::<Vec<bool>>()
                .into(),
        ),
        (
            "covariance_step_warnings",
            rows.iter()
                .map(|r| r.covariance_step_warnings)
                .collect::<Vec<bool>>()
                .into(),
        ),
        ("ofv", num_col(rows.iter().map(|r| Some(r.ofv)).collect())),
        (
            "seconds",
            num_col(rows.iter().map(|r| Some(r.seconds)).collect()),
        ),
    ];
    for j in 0..n_params {
        pairs.push((
            result.parameter_names[j].as_str(),
            num_col(rows.iter().map(|r| r.estimates.get(j).copied()).collect()),
        ));
    }
    if options.keep_covariance {
        for j in 0..n_params {
            pairs.push((
                se_names[j].as_str(),
                num_col(
                    rows.iter()
                        .map(|r| {
                            r.standard_errors
                                .as_ref()
                                .and_then(|s| s.get(j).copied())
                                .flatten()
                        })
                        .collect(),
                ),
            ));
        }
    }
    if options.dofv {
        pairs.push((
            "delta_ofv",
            num_col(rows.iter().map(|r| r.delta_ofv).collect()),
        ));
    }
    // Empty string for "no error", as in `raw_results.csv`; the R wrapper turns
    // it into `NA_character_`.
    pairs.push((
        "error",
        rows.iter()
            .map(|r| r.error.clone().unwrap_or_default())
            .collect::<Vec<String>>()
            .into(),
    ));
    finish_df(pairs, n)
}

/// `bootstrap_diagnostics.csv` as a data frame: the run counts, the exclusion
/// tallies (`excluded: <reason>`) and PsN's diagnostic means (`mean: <name>`),
/// in the file's own order.
fn bootstrap_diagnostics_df(
    samples_requested: usize,
    chi_square_df: usize,
    summary: &BootstrapSummary,
) -> Robj {
    let mut stat: Vec<String> = vec![
        "samples_requested".to_string(),
        "samples_completed".to_string(),
        "samples_included".to_string(),
        "chi_square_df".to_string(),
    ];
    let mut value: Vec<f64> = vec![
        samples_requested as f64,
        summary.n_completed as f64,
        summary.n_included as f64,
        chi_square_df as f64,
    ];
    for (reason, n) in &summary.excluded_by {
        stat.push(format!("excluded: {reason}"));
        value.push(*n as f64);
    }
    for (name, v) in &summary.diagnostic_means {
        stat.push(format!("mean: {name}"));
        value.push(*v);
    }
    let n = stat.len();
    finish_df(vec![("statistic", stat.into()), ("value", value.into())], n)
}

/// Δofv per replicate, or `NULL` when `dofv = FALSE`.
fn bootstrap_delta_ofv_df(result: &BootstrapResult, options: &BootstrapOptions) -> Robj {
    if !options.dofv {
        return ().into();
    }
    let n = result.replicates.len();
    let sample: Vec<i32> = result.replicates.iter().map(|r| r.index as i32).collect();
    let delta: Doubles = result
        .replicates
        .iter()
        .map(|r| match r.delta_ofv {
            Some(v) if !v.is_nan() => Rfloat::from(v),
            _ => Rfloat::na(),
        })
        .collect();
    finish_df(
        vec![("sample", sample.into()), ("delta_ofv", delta.into())],
        n,
    )
}

/// Run the non-parametric case bootstrap.
///
/// `data_path`, `stratify_on` and `directory` use `""` for "unset". `seed`
/// crosses as a double because R has no 64-bit integer. `progress` is either an
/// R function - called as `progress(stage, completed, total, base_fit, sample,
/// ofv, outcome, skipped, fresh)` while the run proceeds - or `NULL` for a run that reports nothing.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_bootstrap(
    model_path: &str,
    data_path: &str,
    samples: i32,
    seed: f64,
    sample_size_keys: Vec<String>,
    sample_size_values: Vec<f64>,
    stratify_on: &str,
    update_inits: bool,
    run_base_model: bool,
    keep_covariance: bool,
    threads: i32,
    skip_minimization_terminated: bool,
    skip_estimate_near_boundary: bool,
    skip_covariance_step_terminated: bool,
    skip_with_covstep_warnings: bool,
    dofv: bool,
    directory: &str,
    confidence_level: f64,
    resume: bool,
    retry_failed: bool,
    verbose: bool,
    progress: Robj,
) -> Robj {
    entry(move || {
        let options = match bootstrap_options_from_r(
            samples,
            seed,
            sample_size_keys,
            sample_size_values,
            stratify_on,
            update_inits,
            run_base_model,
            keep_covariance,
            threads,
            skip_minimization_terminated,
            skip_estimate_near_boundary,
            skip_covariance_step_terminated,
            skip_with_covstep_warnings,
            dofv,
            directory,
            confidence_level,
            resume,
            retry_failed,
        ) {
            Ok(o) => o,
            Err(e) => return Err(format!("ferx_bootstrap: {e}")),
        };

        let data = (!data_path.is_empty()).then_some(data_path);
        let mut prepared = match ferx_core::prepare_run(model_path, data) {
            Ok(p) => p,
            Err(e) => return Err(format!("ferx_bootstrap: {e}")),
        };

        // Install a cancellation token so Ctrl-C aborts the run (#315). There is no
        // `BootstrapOptions::cancel` yet (ferx-core #1161), but there does not need
        // to be: the flag lives on the model's own `fit_options`, and ferx-tools
        // clones those into every replicate's options - and into the dofv pass - so
        // one assignment here reaches the base fit and all of the replicates.
        let cancel = CancelFlag::new();
        prepared.parsed.fit_options.cancel = Some(cancel.clone());
        if verbose {
            if let Some(w) = &prepared.data_path_warning {
                eprintln!("Warning: {w}");
            }
            eprintln!(
                "Bootstrap: {} samples of {} subjects, seed {}",
                options.samples,
                prepared.population.subjects.len(),
                options.seed
            );
        }

        // A handler makes this the watched path; `NULL` keeps the plain one. Both
        // run the fits on a worker thread - the watched one to draw from the R
        // thread, the plain one to poll it for interrupts.
        let outcome = match progress.as_function() {
            Some(callback) => run_bootstrap_reporting(&prepared, &options, &callback, &cancel),
            None => run_bootstrap_cancellable(&prepared, &options, &cancel),
        };

        // Cancellation is reported as a condition, as `ferx_fit()` reports it, and
        // it is checked before the outcome because a cancel does not necessarily
        // produce an `Err`: it does when it lands on the base fit, but a cancel
        // during the replicates comes back as `Ok` with the aborted replicates
        // recorded as *failed* fits. Returning that would be worse than useless - a
        // legitimate-looking table computed over however many replicates happened
        // to finish, with nothing on it to say the run was cut short.
        //
        // The completed replicates are not lost when the run had a `directory`:
        // ferx-tools journals each one as it lands, so they are on disk and
        // `ferx_bootstrap_summarize()` will summarise them.
        if cancel.is_cancelled() {
            match &options.directory {
                Some(dir) => return Err(format!(
                    "ferx_bootstrap: cancelled by user. The replicates that finished are in '{}' - \
                     ferx_bootstrap_summarize() summarises them.",
                    dir.display()
                )),
                None => return Err(
                    "ferx_bootstrap: cancelled by user. No `directory` was set, so the replicates \
                     that finished were held in memory only and are gone; set `directory` to keep \
                     the partial results of a run you may want to stop."
                        .to_string(),
                ),
            }
        }

        let result = match outcome {
            Ok(r) => r,
            Err(e) => return Err(format!("ferx_bootstrap: {e}")),
        };

        let out = List::from_pairs(vec![
            ("parameters", bootstrap_parameters_df(&result.summary)),
            ("raw", bootstrap_raw_df(&result, &options)),
            (
                "diagnostics",
                bootstrap_diagnostics_df(
                    result.replicates.len(),
                    result.n_estimated_parameters,
                    &result.summary,
                ),
            ),
            ("delta_ofv", bootstrap_delta_ofv_df(&result, &options)),
            (
                "parameter_names",
                result.parameter_names.clone().into(),
            ),
            ("subject_ids", result.subject_ids.clone().into()),
            ("n_completed", (result.summary.n_completed as i32).into()),
            ("n_included", (result.summary.n_included as i32).into()),
            (
                "chi_square_df",
                (result.n_estimated_parameters as i32).into(),
            ),
            (
                "confidence_level",
                result.summary.confidence_level.into(),
            ),
            ("model_name", prepared.parsed.model.name.clone().into()),
            ("data_path", prepared.data_path.clone().into()),
        ]);
        Ok(out.into())
    })
}

/// Re-summarise a finished run from its `raw_results.csv` under different
/// exclusion criteria - PsN's `-summarize`. Refits nothing, and rewrites
/// `bootstrap_results.csv` / `bootstrap_diagnostics.csv` in place.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_bootstrap_summarize(
    directory: &str,
    skip_minimization_terminated: bool,
    skip_estimate_near_boundary: bool,
    skip_covariance_step_terminated: bool,
    skip_with_covstep_warnings: bool,
    confidence_level: f64,
) -> Robj {
    entry(move || {
        // `samples` only has to pass `BootstrapOptions::validate`; nothing is drawn
        // on this path, the estimates are read back off disk.
        let options = BootstrapOptions {
            samples: 1,
            skip_minimization_terminated,
            skip_estimate_near_boundary,
            skip_covariance_step_terminated,
            skip_with_covstep_warnings,
            confidence_level,
            ..BootstrapOptions::default()
        };
        let dir = std::path::Path::new(directory);
        let summary = match resummarize(dir, &options) {
            Ok(s) => s,
            Err(e) => return Err(format!("ferx_bootstrap_summarize: {e}")),
        };
        // Read back the two run-level facts the summary does not carry, from the
        // diagnostics file `resummarize` just rewrote.
        let diag = dir.join("bootstrap_diagnostics.csv");
        let requested =
            bootstrap_output::read_diagnostic(&diag, "samples_requested").unwrap_or(0.0) as usize;
        let chi_df = bootstrap_output::read_diagnostic(&diag, "chi_square_df").unwrap_or(0.0) as usize;

        let out = List::from_pairs(vec![
            ("parameters", bootstrap_parameters_df(&summary)),
            (
                "diagnostics",
                bootstrap_diagnostics_df(requested, chi_df, &summary),
            ),
            (
                "parameter_names",
                summary
                    .parameters
                    .iter()
                    .map(|p| p.name.clone())
                    .collect::<Vec<String>>()
                    .into(),
            ),
            ("n_completed", (summary.n_completed as i32).into()),
            ("n_included", (summary.n_included as i32).into()),
            ("chi_square_df", (chi_df as i32).into()),
            ("confidence_level", summary.confidence_level.into()),
            ("directory", directory.to_string().into()),
        ]);
        Ok(out.into())
    })
}

/// GAM covariate pre-screening (internal Rust computation layer).
///
/// All heavy computation (OLS, natural cubic splines, AIC model comparison)
/// runs in Rust. The R side (`ferx_gam_screen`) handles input validation,
/// per-subject covariate aggregation, and data-frame formatting.
///
/// @param eta_names Character vector, length n\_eta.
/// @param eta_flat Numeric vector of length n\_subjects × n\_eta, column-major
///   (all values for ETA 1, then ETA 2, …).  `NA` is treated as missing.
/// @param n_subjects Integer: number of subjects (= number of rows per column).
/// @param shrinkage Numeric vector, length n\_eta.  `NA` → unknown shrinkage.
/// @param cov_names Character vector, length n\_cov.
/// @param cov_flat Numeric vector of length n\_subjects × n\_cov, column-major.
///   `NA` → missing for that subject / covariate.
/// @param cov_kinds Character vector, length n\_cov: `"continuous"` or
///   `"categorical"`.
/// @param spline_df Integer vector of spline degrees of freedom to try.
/// @param include_linear Logical: include the linear form as a candidate.
/// @param shrinkage_warn Numeric fraction; emits a warning string when an
///   ETA's shrinkage exceeds this threshold.
/// @return Named list with parallel vectors (`eta_name`, `covariate`,
///   `delta_aic`, `best_form`, `aic`, `aic_null`, `r_squared`, `shrinkage`)
///   ready to be assembled into a `data.frame`, plus a `warnings` character
///   vector.
/// @keywords internal
#[extendr]
fn ferx_rust_gam_screen(
    eta_names: Vec<String>,
    eta_flat: Vec<f64>,
    n_subjects: i32,
    shrinkage: Vec<f64>,
    cov_names: Vec<String>,
    cov_flat: Vec<f64>,
    cov_kinds: Vec<String>,
    spline_df: Vec<i32>,
    include_linear: bool,
    shrinkage_warn: f64,
) -> List {
    entry(move || {
        let n = n_subjects as usize;
        let n_eta = eta_names.len();
        let n_cov = cov_names.len();

        // Column slices from the flat (column-major) arrays.
        let eta_cols: Vec<&[f64]> = (0..n_eta)
            .map(|j| &eta_flat[j * n..(j + 1) * n])
            .collect();
        let eta_name_refs: Vec<&str> = eta_names.iter().map(|s| s.as_str()).collect();

        let cov_cols: Vec<&[f64]> = (0..n_cov)
            .map(|j| &cov_flat[j * n..(j + 1) * n])
            .collect();
        let cov_name_refs: Vec<&str> = cov_names.iter().map(|s| s.as_str()).collect();

        let cov_kind_parsed: Vec<ferx_core::types::CovariateKind> = cov_kinds
            .iter()
            .map(|s| match s.as_str() {
                "categorical" => ferx_core::CovariateKind::Categorical,
                _ => ferx_core::CovariateKind::Continuous,
            })
            .collect();

        let spline_df_usize: Vec<usize> = spline_df
            .iter()
            .filter(|&&d| d > 0)
            .map(|&d| d as usize)
            .collect();

        let opts = ferx_tools::gam::GamOptions {
            spline_df: spline_df_usize,
            include_linear,
            shrinkage_warn_threshold: shrinkage_warn,
            // `etas` / `covariates` keep their default `None` ("screen all"), which
            // is what this entry point passed explicitly before; spreading the rest
            // keeps a newly added ferx-tools field additive (ferx-core #529).
            ..Default::default()
        };

        let result = ferx_tools::gam::gam_screen_raw(
            &eta_name_refs,
            &eta_cols,
            &shrinkage,
            &cov_name_refs,
            &cov_cols,
            &cov_kind_parsed,
            &opts,
        );

        // Flatten into parallel vectors for the R side.
        // aic_null per row = score.aic + score.delta_aic (= per-covariate null AIC
        // computed inside screen_eta_raw, not stored separately but recoverable
        // since delta_aic = aic_null_local - aic_best).
        let mut out_eta_name: Vec<String> = Vec::new();
        let mut out_covariate: Vec<String> = Vec::new();
        let mut out_delta_aic: Vec<f64> = Vec::new();
        let mut out_best_form: Vec<String> = Vec::new();
        let mut out_aic: Vec<f64> = Vec::new();
        let mut out_aic_null: Vec<f64> = Vec::new();
        let mut out_r_squared: Vec<f64> = Vec::new();
        let mut out_shrinkage: Vec<f64> = Vec::new();

        for eta_res in &result.eta_results {
            for score in &eta_res.covariate_scores {
                out_eta_name.push(eta_res.eta_name.clone());
                out_covariate.push(score.covariate.clone());
                out_delta_aic.push(score.delta_aic);
                out_best_form.push(match &score.best_form {
                    ferx_tools::gam::CovariateForm::Linear => "Linear".into(),
                    ferx_tools::gam::CovariateForm::Spline { df } => format!("Spline(df={df})"),
                    ferx_tools::gam::CovariateForm::Categorical => "Categorical".into(),
                });
                out_aic.push(score.aic);
                out_aic_null.push(score.aic + score.delta_aic);
                out_r_squared.push(score.r_squared);
                out_shrinkage.push(eta_res.shrinkage);
            }
        }

        Ok(list!(
            eta_name  = out_eta_name,
            covariate = out_covariate,
            delta_aic = out_delta_aic,
            best_form = out_best_form,
            aic       = out_aic,
            aic_null  = out_aic_null,
            r_squared = out_r_squared,
            shrinkage = out_shrinkage,
            warnings  = result.warnings
        ))
    })
}

// ---------------------------------------------------------------------------
//  Model-space search: the shared surface (ferx-r #332 Part 1)
// ---------------------------------------------------------------------------
//
// `ferx_search::search` owns the `.ferxsearch` loader, the MFL parser, the
// coverage check and the `@`-symbol resolver. These bindings expose the
// *validation* half of it, so a search space can be inspected and refused
// before the first candidate is fitted. None of them runs a fit; the runner
// (and the tools built on it) arrive with covsearch (ferx-core #1180).
//
// The R side never re-implements the grammar: every rendered feature string
// here comes from `Feature`'s own `Display`, and the candidate-table column
// list comes from `search::TABLE_COLUMNS`, so an engine change shows up in R
// rather than drifting from it.

/// Split an MFL program into the parallel vectors the R side assembles into a
/// feature data frame: the rendered feature, its keyword, and whether it is
/// exploratory (`COVARIATE?` vs `COVARIATE`).
fn search_feature_columns(mfl: &ferx_search::search::Mfl) -> (Vec<String>, Vec<String>, Vec<bool>) {
    let mut feature = Vec::new();
    let mut keyword = Vec::new();
    let mut optional = Vec::new();
    for f in mfl.features() {
        feature.push(f.to_string());
        // `Feature::keyword()` appends `?` for an exploratory statement; the R
        // table carries that as its own logical column, so strip it here.
        let kw = f.keyword();
        optional.push(kw.ends_with('?'));
        keyword.push(kw.trim_end_matches('?').to_string());
    }
    (feature, keyword, optional)
}

/// The coverage table: one row per feature the engine can express, and one row
/// per gap for the features it cannot.
///
/// `check_coverage` reports gaps for a whole program, so it is run per feature
/// to keep covered features in the table too - the point of the R-side table
/// is that an unsupported feature is a *row*, not an aborted run. A gap names
/// the offending mode (`ELIMINATION(MM)`) rather than the source statement
/// (`ELIMINATION(*)`), which is the more useful of the two identities.
fn search_coverage_rows(mfl: &ferx_search::search::Mfl) -> (Vec<String>, Vec<bool>, Vec<String>) {
    let mut feature = Vec::new();
    let mut covered = Vec::new();
    let mut reason = Vec::new();
    let mut gaps_seen: std::collections::HashSet<(String, String)> =
        std::collections::HashSet::new();
    for f in mfl.features() {
        let one = ferx_search::search::Mfl {
            statements: vec![ferx_search::search::Statement::Feature(f.clone())],
        };
        match ferx_search::search::check_coverage(&one) {
            Ok(()) => {
                feature.push(f.to_string());
                covered.push(true);
                reason.push(String::new());
            }
            Err(e) => {
                for gap in e.gaps {
                    // `check_coverage` deduplicates gaps across a whole
                    // program; running it per feature would otherwise report
                    // `ELIMINATION(MM); ELIMINATION(MM)` twice. Dedupe on the
                    // pair the engine dedupes on, and only among gaps - two
                    // identical covered statements stay two rows, because the
                    // covered rows are the source features as written.
                    if gaps_seen.insert((gap.feature.clone(), gap.reason.clone())) {
                        feature.push(gap.feature);
                        covered.push(false);
                        reason.push(gap.reason);
                    }
                }
            }
        }
    }
    (feature, covered, reason)
}

/// `[rank] type` as its TOML spelling, so the value R reports back is the one
/// a user would write in the file.
///
/// `None` is a file that states no `[rank] type`, which leaves the choice to
/// whichever tool runs the config (covsearch ranks on OFV, the others on their
/// own default). It comes back as the empty string and reaches R as `NA`, the
/// same "not stated" convention `[rank] cutoff` already uses.
fn search_rank_label(kind: Option<ferx_search::search::RankType>) -> &'static str {
    let Some(kind) = kind else { return "" };
    match kind {
        ferx_search::search::RankType::Ofv => "ofv",
        ferx_search::search::RankType::Aic => "aic",
        ferx_search::search::RankType::Bic => "bic",
        ferx_search::search::RankType::BicMixed => "bic_mixed",
        ferx_search::search::RankType::BicIiv => "bic_iiv",
        ferx_search::search::RankType::BicRandom => "bic_random",
        ferx_search::search::RankType::BicFixed => "bic_fixed",
        ferx_search::search::RankType::Penalized => "penalized",
    }
}

/// The `[rank.penalties]` schedule as parallel vectors: every charge the
/// engine knows, its effective value, and whether the file changed it.
///
/// The effective schedule is what a `penalized` criterion would actually
/// charge - `[rank.penalties]` overlaid on pyDarwin's defaults - so R reports
/// the numbers the run would use rather than the keys the file happened to
/// spell. `set` is that difference, computed here against
/// `Penalties::default()` because only Rust holds the defaults. A file that
/// restates a default is indistinguishable from one that omits it, which is
/// the honest reading: the two runs are the same run.
fn search_penalty_columns(
    p: &ferx_search::search::Penalties,
) -> (Vec<String>, Vec<f64>, Vec<String>) {
    let d = ferx_search::search::Penalties::default();
    let rows: [(&str, f64, f64); 12] = [
        ("theta", p.theta, d.theta),
        ("omega", p.omega, d.omega),
        ("sigma", p.sigma, d.sigma),
        ("convergence", p.convergence, d.convergence),
        ("covariance", p.covariance, d.covariance),
        ("correlation", p.correlation, d.correlation),
        ("max_correlation", p.max_correlation, d.max_correlation),
        ("condition_number", p.condition_number, d.condition_number),
        (
            "max_condition_number",
            p.max_condition_number,
            d.max_condition_number,
        ),
        ("non_influential", p.non_influential, d.non_influential),
        ("crash", p.crash, d.crash),
        ("gate", p.gate, d.gate),
    ];

    let mut name = Vec::with_capacity(rows.len());
    let mut value = Vec::with_capacity(rows.len());
    let mut set = Vec::new();
    for (key, v, default) in rows {
        name.push(key.to_string());
        value.push(v);
        if v != default {
            set.push(key.to_string());
        }
    }
    (name, value, set)
}

/// Load and validate a `.ferxsearch` configuration file.
///
/// The engine's loader is the whole validation: an unknown section, an
/// unparseable `[space] mfl`, an empty space, a coverage gap or an
/// unimplemented `[rank] type` are all errors here, before any fit.
///
/// @param path Path to a `.ferxsearch` file
/// @return Named list with the resolved `base` / `data` / `dir` paths, the
///   `[space]` source and its parallel feature vectors (`feature`, `keyword`,
///   `optional`), the rank settings including the effective `[rank.penalties]`
///   schedule (`penalty_name` / `penalty_value`, with `penalty_set` naming the
///   charges the file changed), the *effective* strictness gate plus the
///   keys the file set explicitly (`strictness_set`), the `[run]` settings,
///   and the names of the tool sections the file carries.
/// @keywords internal
#[extendr]
fn ferx_rust_search_config_load(path: &str) -> List {
    entry(move || {
        let cfg = match ferx_search::search::SearchConfig::load(path) {
            Ok(cfg) => cfg,
            Err(e) => return Err(e),
        };

        let (feature, keyword, optional) = search_feature_columns(&cfg.mfl);

        // The effective gate: the file's keys overlaid on ferx-core's defaults, so
        // R reports what the search would actually enforce. `strictness_set` says
        // which of them the file stated, for a print method that wants to show the
        // difference.
        let gate = cfg.strictness.strictness();
        let mut strictness_set: Vec<String> = Vec::new();
        {
            let s = &cfg.strictness;
            let mut stated = |set: bool, name: &str| {
                if set {
                    strictness_set.push(name.to_string());
                }
            };
            stated(s.require_converged.is_some(), "require_converged");
            stated(s.require_covariance.is_some(), "require_covariance");
            stated(s.max_condition_number.is_some(), "max_condition_number");
            stated(s.max_correlation.is_some(), "max_correlation");
            stated(s.reject_on_boundary.is_some(), "reject_on_boundary");
            stated(s.reject_init_stall.is_some(), "reject_init_stall");
        }

        // NaN is the "no value" sentinel for the optional numerics (the R side maps
        // it to NA); 0 is the sentinel for `[run] threads`, whose absence means
        // "let the runner choose".
        let nan_if_none = |v: Option<f64>| v.unwrap_or(f64::NAN);

        // The effective penalty schedule, on the same "report what would run"
        // footing as the strictness gate above: `[rank.penalties]` is read whatever
        // the `[rank] type`, since a global search charges the search-level
        // penalties under any criterion.
        let (penalty_name, penalty_value, penalty_set) =
            search_penalty_columns(&cfg.rank.penalties());

        Ok(list!(
            base = cfg.base.to_string_lossy().into_owned(),
            data = cfg
                .data
                .as_ref()
                .map(|d| d.to_string_lossy().into_owned())
                .unwrap_or_default(),
            dir = cfg.dir.to_string_lossy().into_owned(),
            mfl = cfg.mfl_source.clone(),
            feature = feature,
            keyword = keyword,
            optional = optional,
            rank_type = search_rank_label(cfg.rank.kind),
            rank_cutoff = nan_if_none(cfg.rank.cutoff),
            penalty_name = penalty_name,
            penalty_value = penalty_value,
            penalty_set = penalty_set,
            require_converged = gate.require_converged,
            require_covariance = gate.require_covariance,
            max_condition_number = nan_if_none(gate.max_condition_number),
            max_correlation = nan_if_none(gate.max_correlation),
            reject_on_boundary = gate.reject_on_boundary,
            reject_init_stall = gate.reject_init_stall,
            strictness_set = strictness_set,
            threads = cfg.run.threads.unwrap_or(0) as i32,
            retries = cfg.run.retries as i32,
            cache_dir = cfg
                .run
                .cache_dir
                .as_ref()
                .map(|d| cfg.dir.join(d).to_string_lossy().into_owned())
                .unwrap_or_default(),
            resume = cfg.run.resume,
            tools = cfg.tools.keys().cloned().collect::<Vec<String>>(),
        ))
    })
}

/// Parse an MFL search space, optionally resolving it against a base model.
///
/// With no model the space is parsed and returned as written. With one, every
/// `@`-symbol and wildcard is resolved against the model's individual
/// parameters, its template line, its `[covariates]` block and the dataset, so
/// the returned features are the ground space the search would explore.
///
/// @param mfl MFL source text
/// @param model_path Path to a `.ferx` model, or `""` to skip resolution
/// @param data_path Path to the dataset, or `""` to use the model's `[data]`
/// @return Named list: the parsed `feature` / `keyword` / `optional` vectors,
///   a `resolved` flag, the resolved feature vectors (`resolved_*`, empty when
///   no model was given), the ground covariate effects as parallel vectors
///   (`effect_parameter`, `effect_covariate`, `effect_form`, `effect_op`,
///   `effect_optional`), and the resolver's `notes`.
/// @keywords internal
#[extendr]
fn ferx_rust_search_space_parse(mfl: &str, model_path: &str, data_path: &str) -> List {
    entry(move || {
        use ferx_search::search::mfl::Mode as _;

        let parsed = match ferx_search::search::Mfl::parse(mfl) {
            Ok(m) => m,
            Err(e) => return Err(e),
        };
        let (feature, keyword, optional) = search_feature_columns(&parsed);

        if model_path.is_empty() {
            return Ok(list!(
                mfl = mfl.to_string(),
                feature = feature,
                keyword = keyword,
                optional = optional,
                resolved = false,
                resolved_feature = Vec::<String>::new(),
                resolved_keyword = Vec::<String>::new(),
                resolved_optional = Vec::<bool>::new(),
                effect_parameter = Vec::<String>::new(),
                effect_covariate = Vec::<String>::new(),
                effect_form = Vec::<String>::new(),
                effect_op = Vec::<String>::new(),
                effect_optional = Vec::<bool>::new(),
                notes = Vec::<String>::new(),
            ));
        }

        let data_opt: Option<&str> = if data_path.is_empty() {
            None
        } else {
            Some(data_path)
        };
        // `prepare_run` returns `EngineError` (ferx-core #1772); its code
        // reaches R through `engine_refusal`, the text byte for byte as before.
        let prepared = match ferx_core::prepare_run(model_path, data_opt) {
            Ok(p) => p,
            Err(e) => return Err(engine_refusal("", e)),
        };
        let source = match std::fs::read_to_string(model_path) {
            Ok(s) => s,
            Err(e) => return Err(format!("cannot read {model_path}: {e}")),
        };
        let text = match ferx_core::edit::ModelText::parse(&source) {
            Ok(t) => t,
            Err(e) => return Err(e),
        };
        let ctx = match ferx_search::search::ModelContext::from_model(
            &prepared.parsed,
            &text,
            &prepared.population,
        ) {
            Ok(c) => c,
            Err(e) => return Err(e),
        };
        let resolved = match ferx_search::search::resolve(&parsed, &ctx) {
            Ok(r) => r,
            Err(e) => return Err(e),
        };

        let (r_feature, r_keyword, r_optional) = search_feature_columns(&resolved.mfl);

        let n = resolved.covariate_effects.len();
        let mut effect_parameter = Vec::with_capacity(n);
        let mut effect_covariate = Vec::with_capacity(n);
        let mut effect_form = Vec::with_capacity(n);
        let mut effect_op = Vec::with_capacity(n);
        let mut effect_optional = Vec::with_capacity(n);
        for spec in &resolved.covariate_effects {
            effect_parameter.push(spec.parameter.clone());
            effect_covariate.push(spec.covariate.clone());
            effect_form.push(spec.effect.label().to_string());
            effect_op.push(spec.op.label().to_string());
            effect_optional.push(spec.optional);
        }

        Ok(list!(
            mfl = mfl.to_string(),
            feature = feature,
            keyword = keyword,
            optional = optional,
            resolved = true,
            resolved_feature = r_feature,
            resolved_keyword = r_keyword,
            resolved_optional = r_optional,
            effect_parameter = effect_parameter,
            effect_covariate = effect_covariate,
            effect_form = effect_form,
            effect_op = effect_op,
            effect_optional = effect_optional,
            notes = resolved.notes.clone(),
        ))
    })
}

/// Coverage-check an MFL space without aborting on a gap.
///
/// @param mfl MFL source text
/// @return Named list with parallel `feature`, `covered` and `reason` vectors
/// @keywords internal
#[extendr]
fn ferx_rust_search_coverage(mfl: &str) -> List {
    entry(move || {
        let parsed = match ferx_search::search::Mfl::parse(mfl) {
            Ok(m) => m,
            Err(e) => return Err(e),
        };
        let (feature, covered, reason) = search_coverage_rows(&parsed);
        Ok(list!(feature = feature, covered = covered, reason = reason))
    })
}

/// The columns of a search run's `candidates.csv`, in order, from the engine.
///
/// @return Character vector of column names
/// @keywords internal
#[extendr]
fn ferx_rust_search_table_columns() -> Vec<String> {
    entry(move || {
        Ok(ferx_search::search::TABLE_COLUMNS
            .iter()
            .map(|s| s.to_string())
            .collect())
    })
}

// ---------------------------------------------------------------------------
//  Model-space search: the tools (ferx-r #332 Parts 2 and 3)
// ---------------------------------------------------------------------------
//
// covsearch and allometry, over `ferx_search::covsearch` / `ferx_search::
// allometry` (ferx-core #1180). Two rules hold for every tool added here:
//
//  1. **One grammar.** The inline entry form does not translate R arguments
//     into MFL - it renders a `.ferxsearch` file and hands it to the engine's
//     own loader, so the two entry forms cannot disagree about what a space
//     means. The R side quotes the user's MFL verbatim and never parses it.
//  2. **The table is the engine's.** Every column of the step table is built
//     from `covsearch::StepRow` in the order of `covsearch::STEP_COLUMNS`, so
//     the R object and the run's own `steps.csv` are the same table.

/// Escape a string for a TOML basic string (`"..."`).
///
/// Only the two characters TOML requires escaping in a path or an identifier;
/// a control character in a file path is a pathology this does not need to
/// serve.
fn toml_basic(s: &str) -> String {
    format!("\"{}\"", s.replace('\\', "\\\\").replace('"', "\\\""))
}

/// Render the `.ferxsearch` text for an inline call.
///
/// This is the *whole* of the inline entry form: the arguments become a config
/// file, and the engine's loader takes it from there. `[space] mfl` is emitted
/// as a TOML literal string so the MFL reaches the parser exactly as the user
/// wrote it, with no escaping rules of ours in between.
#[allow(clippy::too_many_arguments)]
fn search_config_text(
    model_path: &str,
    data_path: &str,
    mfl: &str,
    rank: &str,
    rank_cutoff: f64,
    threads: i32,
    retries: i32,
    resume: bool,
    tool_section: &str,
) -> String {
    let mut out = format!("base = {}\n", toml_basic(model_path));
    if !data_path.is_empty() {
        out.push_str(&format!("data = {}\n", toml_basic(data_path)));
    }
    if !mfl.is_empty() {
        out.push_str(&format!("\n[space]\nmfl = '''\n{mfl}\n'''\n"));
    }
    if !rank.is_empty() || rank_cutoff.is_finite() {
        out.push_str("\n[rank]\n");
        if !rank.is_empty() {
            out.push_str(&format!("type = {}\n", toml_basic(rank)));
        }
        if rank_cutoff.is_finite() {
            out.push_str(&format!("cutoff = {rank_cutoff}\n"));
        }
    }
    out.push_str("\n[run]\n");
    if threads > 0 {
        out.push_str(&format!("threads = {threads}\n"));
    }
    if retries >= 0 {
        out.push_str(&format!("retries = {retries}\n"));
    }
    out.push_str(&format!("resume = {resume}\n"));
    out.push_str(tool_section);
    out
}

/// Load the config for a tool call: a `.ferxsearch` file when one was given,
/// otherwise the file the inline arguments render to.
///
/// `run` overrides (`threads`, `retries`, `resume`) apply to both forms, since
/// they say how to run a search rather than what to search - a user resuming a
/// file-driven run should not have to edit the file to do it.
fn search_config_for_tool(
    config_path: &str,
    inline_text: &str,
    inline_dir: &Path,
    threads: i32,
    retries: i32,
    resume: bool,
) -> std::result::Result<ferx_search::search::SearchConfig, String> {
    let mut config = if config_path.is_empty() {
        ferx_search::search::SearchConfig::from_str(inline_text, inline_dir)?
    } else {
        ferx_search::search::SearchConfig::load(Path::new(config_path))?
    };
    if threads > 0 {
        config.run.threads = Some(threads as usize);
    }
    if retries >= 0 {
        config.run.retries = retries as usize;
    }
    if resume {
        config.run.resume = true;
    }
    Ok(config)
}

/// Where a search's progress goes (#677), by the `progress` code the R wrapper
/// sends: `0` nowhere, `1` the per-step summary on stderr (the interactive
/// form, unchanged), `2` that summary *and* a line per candidate on R's stdout.
///
/// The progress callbacks run on the engine's worker threads, and R's console
/// may only be written from the thread that entered `.Call` - so in the
/// `"lines"` mode a callback only queues its line, and
/// [`run_search_cancellable`] prints the queue from the R thread on its
/// interrupt tick, flushing after each batch so a piped `Rscript` stdout is
/// not held in a block buffer.
struct SearchLog {
    mode: i32,
    pending: std::sync::Mutex<Vec<String>>,
}

impl SearchLog {
    fn new(mode: i32) -> Self {
        Self {
            mode,
            pending: std::sync::Mutex::new(Vec::new()),
        }
    }

    fn off(&self) -> bool {
        self.mode <= 0
    }

    /// One step-level line.
    fn line(&self, text: String) {
        match self.mode {
            1 => eprintln!("{text}"),
            m if m >= 2 => {
                if let Ok(mut q) = self.pending.lock() {
                    q.push(text);
                }
            }
            _ => {}
        }
    }

    /// One candidate's line; only the `"lines"` mode carries them. `tool`
    /// names the tool that fitted it, for a pipeline (`ferx_amd()`) that runs
    /// several.
    fn candidate(&self, c: &ferx_search::search::CandidateFinished, tool: Option<&str>) {
        if self.mode >= 2 {
            self.line(candidate_line(c, tool));
        }
    }

    /// Print what the workers queued. R thread only.
    fn flush(&self) {
        let lines = match self.pending.lock() {
            Ok(mut q) if !q.is_empty() => std::mem::take(&mut *q),
            _ => return,
        };
        for l in lines {
            rprintln!("{}", l);
        }
        unsafe { R_FlushConsole() };
    }
}

/// `log.line(format!(..))`, so the step summaries read like the `eprintln!`
/// calls they replaced.
macro_rules! slog {
    ($log:expr, $($arg:tt)*) => {
        $log.line(format!($($arg)*))
    };
}

/// One candidate as a single log line:
///
/// `candidate layer-1 m2 [ABS=FO;PERIPH=1]: OFV 512.345, criterion 520.345, passed (3.2s)`
///
/// `failed (<gate>)` in place of `passed` names the strictness gates it
/// failed, or the compile / fit error.
fn candidate_line(c: &ferx_search::search::CandidateFinished, tool: Option<&str>) -> String {
    let num = |v: Option<f64>| {
        v.filter(|v| v.is_finite())
            .map(|v| format!("{v:.3}"))
            .unwrap_or_else(|| "-".to_string())
    };
    let mut line = String::from("candidate ");
    if let Some(t) = tool {
        line.push_str(t);
        line.push(' ');
    }
    line.push_str(&c.step);
    line.push(' ');
    line.push_str(&c.id);
    if !c.description.is_empty() {
        line.push_str(&format!(" [{}]", c.description));
    }
    line.push_str(&format!(
        ": OFV {}, criterion {}, ",
        num(c.ofv),
        num(c.criterion)
    ));
    if c.passed {
        line.push_str("passed");
    } else {
        // A gate list or an error message may span lines; a log record may not.
        let gate = c
            .failed_gate
            .as_deref()
            .unwrap_or("not eligible")
            .split_whitespace()
            .collect::<Vec<_>>()
            .join(" ");
        line.push_str(&format!("failed ({gate})"));
    }
    if let Some(d) = &c.duplicate_of {
        line.push_str(&format!(", duplicate of {d}"));
    } else if c.reused {
        line.push_str(", reused");
    }
    if c.seconds > 0.0 {
        line.push_str(&format!(" ({:.1}s)", c.seconds));
    }
    line
}

/// Run a search on a worker thread while this thread services Ctrl-C.
///
/// The same shape as [`run_bootstrap_cancellable`], and for the same reason
/// (#315): nothing services R interrupts while the main thread sits inside
/// `.Call`. The engine's tools take a `CancelFlag` of their own *and* the flag
/// reaches every candidate fit through the base model's `fit_options`, so an
/// interrupt stops the in-flight fits as well as the candidate loop.
///
/// `log`, when given, is drained on the same tick: its `"lines"` output is
/// queued by the worker threads and printed here, on the R thread, the only
/// one allowed to write to R's console (#677).
fn run_search_cancellable<T, F>(
    cancel: &CancelFlag,
    log: Option<&SearchLog>,
    work: F,
) -> std::result::Result<T, String>
where
    T: Send,
    F: FnOnce() -> std::result::Result<T, String> + Send,
{
    std::thread::scope(|scope| {
        let (done_tx, done_rx) = std::sync::mpsc::channel::<()>();
        let worker = scope.spawn(move || {
            let r = work();
            let _ = done_tx.send(());
            r
        });
        loop {
            match done_rx.recv_timeout(std::time::Duration::from_millis(POLL_MS)) {
                Ok(()) | Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => break,
                Err(std::sync::mpsc::RecvTimeoutError::Timeout) => {
                    if pending_interrupt() {
                        cancel.cancel();
                    }
                    if let Some(log) = log {
                        log.flush();
                    }
                }
            }
        }
        // The last lines can land after the last tick.
        if let Some(log) = log {
            log.flush();
        }
        match worker.join() {
            Ok(result) => result,
            Err(_) => Err("the search panicked".to_string()),
        }
    })
}

/// A tri-state logical for R: `""` is NA, so a column that has no value for a
/// row (a candidate that never fitted has no `converged`) stays distinguishable
/// from `FALSE`.
fn opt_bool_chr(v: Option<bool>) -> String {
    v.map(|b| b.to_string()).unwrap_or_default()
}

/// `None` as `NaN`, the sentinel the R side maps to `NA_real_`.
fn opt_f64(v: Option<f64>) -> f64 {
    v.unwrap_or(f64::NAN)
}

/// The fitted model as an R fit list.
///
/// `fit_result_to_list` needs the *candidate's* compiled model, not the base
/// model's: a winning covariate model carries thetas the base does not, and
/// the per-subject estimates are built against it. The model text is therefore
/// written to a temporary file and prepared - a parse and a data read, no fit.
fn search_final_fit(
    fit: &FitResult,
    model_text: &str,
    data_path: &str,
) -> std::result::Result<List, String> {
    // The scratch directory is unique per call and removed on every path out,
    // including the error ones: `R CMD check` reports anything left behind in
    // the session temp directory as detritus.
    static SEQ: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    let seq = SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!("ferx-search-{}-{seq}", std::process::id()));
    std::fs::create_dir_all(&dir).map_err(|e| format!("cannot create `{}`: {e}", dir.display()))?;

    let path = dir.join("final.ferx");
    let data = (!data_path.is_empty()).then_some(data_path);
    let out = std::fs::write(&path, model_text)
        .map_err(|e| format!("cannot write `{}`: {e}", path.display()))
        .and_then(|()| {
            // `to_string()`, not `engine_refusal`: every caller re-prefixes
            // this text (`ferx_covsearch: ...`), so a recorded code could
            // never match the raised message (#587 review, finding 2).
            ferx_core::prepare_run(&path.to_string_lossy(), data).map_err(|e| e.to_string())
        })
        .and_then(|prepared| {
            // `prepare_run` binds level blocks, so a search fit carries the same
            // `theta_levels` as `ferx_fit()` and can drive `ferx_simulate()` too.
            fit_result_to_list(
                fit,
                &prepared.population,
                &prepared.parsed.model,
                &prepared.parsed.bindings,
                model_text,
            )
        });

    let _ = std::fs::remove_file(&path);
    let _ = std::fs::remove_dir(&dir);
    out
}

/// Stepwise covariate modelling - PsN `scm`, Pharmpy `covsearch`.
///
/// Takes either a `.ferxsearch` file (`config_path`) or the inline arguments,
/// which are rendered into one. Returns the step table in the engine's own
/// `STEP_COLUMNS` order, the final relation set, the final model text and the
/// winning fit.
///
/// @param config_path Path to a `.ferxsearch` file, or `""` for the inline form
/// @param model_path Base model (inline form only)
/// @param data_path Dataset, or `""` to use the model's `[data]` block
/// @param mfl MFL search space, quoted verbatim (inline form only)
/// @param algorithm `"scm-forward"` or `"scm-forward-then-backward"`; `""`
///   keeps the engine default
/// @param p_forward,p_backward Significance levels; `NaN` keeps the default
/// @param max_steps Step cap; `<= 0` for unlimited
/// @param adaptive Adaptive scope reduction: `1` on, `0` off, `-1` unset
/// @param rank `[rank] type`; `""` keeps the tool default
/// @param rank_cutoff `[rank] cutoff`; `NaN` keeps the default
/// @param threads Worker threads; `<= 0` lets the runner choose
/// @param retries Perturbed restarts per candidate; `< 0` keeps the default
/// @param resume Reuse the fits already journalled in `directory`
/// @param directory Where journals, `steps.csv` and `final.ferx` go; `""`
///   keeps the run in memory
/// @param progress `0` silent, `1` the engine's step progress on stderr, `2`
///   that and a line per candidate on R's stdout (#677)
/// @return Named list: the step-table columns, `included_*`, `base_model`,
///   `final_model`, `final_fit`, `notes` and `cancelled`
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_covsearch(
    config_path: &str,
    model_path: &str,
    data_path: &str,
    mfl: &str,
    algorithm: &str,
    p_forward: f64,
    p_backward: f64,
    max_steps: i32,
    adaptive: i32,
    rank: &str,
    rank_cutoff: f64,
    threads: i32,
    retries: i32,
    resume: bool,
    directory: &str,
    progress: i32,
) -> Robj {
    entry(move || {
        let mut section = String::from("\n[covsearch]\n");
        if !algorithm.is_empty() {
            section.push_str(&format!("algorithm = {}\n", toml_basic(algorithm)));
        }
        if p_forward.is_finite() {
            section.push_str(&format!("p_forward = {p_forward}\n"));
        }
        if p_backward.is_finite() {
            section.push_str(&format!("p_backward = {p_backward}\n"));
        }
        if max_steps > 0 {
            section.push_str(&format!("max_steps = {max_steps}\n"));
        }
        if adaptive >= 0 {
            section.push_str(&format!("adaptive_scope_reduction = {}\n", adaptive == 1));
        }
        let text = search_config_text(
            model_path,
            data_path,
            mfl,
            rank,
            rank_cutoff,
            threads,
            retries,
            resume,
            &section,
        );
        let inline_dir = std::env::current_dir().unwrap_or_else(|_| std::path::PathBuf::from("."));
        let config = match search_config_for_tool(
            config_path,
            &text,
            &inline_dir,
            threads,
            retries,
            resume,
        ) {
            Ok(c) => c,
            Err(e) => return Err(format!("ferx_covsearch: {e}")),
        };
        // Refuse a space covsearch cannot honour before the dataset is read - a
        // structural feature here is a file meant for modelsearch.
        if let Err(e) = ferx_search::covsearch::CovsearchOptions::from_config(&config) {
            return Err(format!("ferx_covsearch: {e}"));
        }
        let mut base = match config.load_base() {
            Ok(b) => b,
            Err(e) => return Err(format!("ferx_covsearch: {e}")),
        };

        // One flag, two paths into the engine: `CovsearchRun::cancel` stops the
        // candidate loop, and the copy on `fit_options` unwinds the fits already
        // in flight (the same wiring `ferx_bootstrap()` uses).
        let cancel = CancelFlag::new();
        base.prepared.parsed.fit_options.cancel = Some(cancel.clone());

        let dir = (!directory.is_empty()).then(|| std::path::PathBuf::from(directory));
        let log = SearchLog::new(progress);
        let report = |event: ferx_search::covsearch::CovsearchEvent| {
            use ferx_search::covsearch::{CovsearchEvent as E, Phase};
            if log.off() {
                return;
            }
            match event {
                E::BaseStarted => slog!(log, "Fitting the base model..."),
                E::BaseFinished { ofv, n_parameters } => {
                    slog!(log, "Base model: OFV {ofv:.3}, {n_parameters} free parameters")
                }
                E::StepStarted {
                    step,
                    phase,
                    candidates,
                } => slog!(log, 
                    "Step {step} ({}): fitting {candidates} candidate{}...",
                    phase.label(),
                    if candidates == 1 { "" } else { "s" }
                ),
                E::StepFinished {
                    step,
                    phase,
                    selected,
                } => match selected {
                    Some((effect, ofv)) => slog!(log, 
                        "Step {step} ({}): {} {} (OFV {ofv:.3})",
                        phase.label(),
                        if phase == Phase::Backward {
                            "removed"
                        } else {
                            "added"
                        },
                        effect.label()
                    ),
                    None => slog!(log, "Step {step} ({}): nothing accepted", phase.label()),
                },
                E::CandidateFinished(c) => log.candidate(&c, None),
                // The event enum is #[non_exhaustive].
                _ => {}
            }
        };

        let result = match run_search_cancellable(&cancel, Some(&log), || {
            ferx_search::covsearch::run_covsearch(
                &config,
                &base,
                ferx_search::covsearch::CovsearchRun {
                    dir: dir.clone(),
                    threads: config.run.threads,
                    cancel: Some(cancel.clone()),
                    progress: Some(&report),
                },
            )
        }) {
            Ok(r) => r,
            Err(e) => return Err(format!("ferx_covsearch: {e}")),
        };

        // The step table, column for column as `STEP_COLUMNS` orders it.
        let n = result.steps.len();
        let mut step = Vec::with_capacity(n);
        let mut phase = Vec::with_capacity(n);
        let mut candidate = Vec::with_capacity(n);
        let mut parameter = Vec::with_capacity(n);
        let mut covariate = Vec::with_capacity(n);
        let mut form = Vec::with_capacity(n);
        let mut parent_ofv = Vec::with_capacity(n);
        let mut ofv = Vec::with_capacity(n);
        let mut dofv = Vec::with_capacity(n);
        let mut df = Vec::with_capacity(n);
        let mut p_value = Vec::with_capacity(n);
        let mut alpha = Vec::with_capacity(n);
        let mut significant = Vec::with_capacity(n);
        let mut selected = Vec::with_capacity(n);
        let mut converged = Vec::with_capacity(n);
        let mut passed = Vec::with_capacity(n);
        let mut failures = Vec::with_capacity(n);
        for r in &result.steps {
            step.push(r.step as i32);
            phase.push(r.phase.label().to_string());
            candidate.push(r.candidate.clone());
            parameter.push(r.effect.parameter.clone());
            covariate.push(r.effect.covariate.clone());
            form.push(r.effect.form_label().to_string());
            parent_ofv.push(r.parent_ofv);
            ofv.push(opt_f64(r.ofv));
            dofv.push(opt_f64(r.lrt.map(|t| t.dofv)));
            df.push(opt_f64(r.lrt.map(|t| t.df as f64)));
            p_value.push(opt_f64(r.lrt.map(|t| t.p_value)));
            alpha.push(opt_f64(r.lrt.map(|t| t.alpha)));
            significant.push(opt_bool_chr(r.lrt.map(|t| t.significant)));
            selected.push(r.selected);
            converged.push(opt_bool_chr(r.converged));
            passed.push(r.passed);
            // The engine's own fallback: a candidate with no gate failure but a
            // reason it could not be compared says so in the same column.
            failures.push(if r.failures.is_empty() {
                r.note.clone().unwrap_or_default()
            } else {
                r.failures.join("; ")
            });
        }

        let included_parameter: Vec<String> =
            result.included.iter().map(|i| i.effect.parameter.clone()).collect();
        let included_covariate: Vec<String> =
            result.included.iter().map(|i| i.effect.covariate.clone()).collect();
        let included_form: Vec<String> = result
            .included
            .iter()
            .map(|i| i.effect.form_label().to_string())
            .collect();
        let included_origin: Vec<String> =
            result.included.iter().map(|i| i.origin.label()).collect();

        let final_model = result.final_model.render();
        let final_fit: Robj = match &result.final_fit {
            Some(fit) => match search_final_fit(fit, &final_model, &base.prepared.data_path) {
                Ok(l) => l.into(),
                Err(e) => return Err(format!("ferx_covsearch: {e}")),
            },
            None => NULL.into(),
        };

        Ok(list!(
            step = step,
            phase = phase,
            candidate = candidate,
            parameter = parameter,
            covariate = covariate,
            form = form,
            parent_ofv = parent_ofv,
            ofv = ofv,
            dofv = dofv,
            df = df,
            p_value = p_value,
            alpha = alpha,
            significant = significant,
            selected = selected,
            converged = converged,
            passed = passed,
            failures = failures,
            included_parameter = included_parameter,
            included_covariate = included_covariate,
            included_form = included_form,
            included_origin = included_origin,
            base_model = result.base_model.render(),
            base_ofv = result.base_ofv,
            final_model = final_model,
            final_ofv = result.final_ofv,
            final_step = result.final_step as i32,
            final_fit = final_fit,
            algorithm = ferx_search::covsearch::CovsearchOptions::from_config(&config)
                .map(|o| o.algorithm.label().to_string())
                .unwrap_or_default(),
            directory = directory.to_string(),
            // The base model as the config resolved it, so the R object names the
            // same file in both entry forms.
            model = config.base.to_string_lossy().into_owned(),
            data = base.prepared.data_path.clone(),
            notes = result.notes.clone(),
            cancelled = result.cancelled,
        )
        .into())
    })
}

/// Allometric scaling - Pharmpy's `allometry`.
///
/// With `fit = FALSE` this is a model transform: the scaled model text and the
/// scalings it applied, with nothing fitted. With `fit = TRUE` the base and the
/// scaled model are fitted side by side and both outcomes returned.
///
/// @param config_path Path to a `.ferxsearch` carrying `ALLOMETRY(WT, 70)`, or
///   `""` to use the arguments below
/// @param model_path Base model (when no config file is given)
/// @param data_path Dataset, or `""` to use the model's `[data]` block
/// @param covariate The size covariate
/// @param reference The reference value it is divided by
/// @param parameters Parameters to scale; empty for the template's clearances
///   and volumes
/// @param exponents One exponent per `parameters` entry; empty for the
///   convention (0.75 for a clearance, 1.0 for a volume)
/// @param fixed Fix the exponents, or estimate them from those values
/// @param lower,upper Bounds of an estimated exponent
/// @param threads Worker threads; `<= 0` lets the runner choose
/// @param retries Perturbed restarts per fit; `< 0` keeps the default
/// @param directory Where the two fits are journalled; `""` keeps them in
///   memory
/// @param fit Fit the two models, or only build the scaled one
/// @return Named list: the scalings, the scaled model text, and (when fitted)
///   both outcomes
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_allometry(
    config_path: &str,
    model_path: &str,
    data_path: &str,
    covariate: &str,
    reference: f64,
    parameters: Vec<String>,
    exponents: Vec<f64>,
    fixed: bool,
    lower: f64,
    upper: f64,
    threads: i32,
    retries: i32,
    directory: &str,
    fit: bool,
) -> Robj {
    entry(move || {
        let (base, mut options, mut run_options) = if config_path.is_empty() {
            let data = (!data_path.is_empty()).then_some(data_path);
            let prepared = match ferx_core::prepare_run(model_path, data) {
                Ok(p) => p,
                Err(e) => return Err(format!("ferx_allometry: {e}")),
            };
            let text = match std::fs::read_to_string(model_path)
                .map_err(|e| format!("cannot read {model_path}: {e}"))
                .and_then(|s| ferx_core::edit::ModelText::parse(&s))
            {
                Ok(t) => t,
                Err(e) => return Err(format!("ferx_allometry: {e}")),
            };
            (
                ferx_search::search::BaseModel { prepared, text },
                ferx_search::allometry::AllometryOptions::default(),
                ferx_search::search::RunOptions::default(),
            )
        } else {
            let config = match ferx_search::search::SearchConfig::load(Path::new(config_path)) {
                Ok(c) => c,
                Err(e) => return Err(format!("ferx_allometry: {e}")),
            };
            let options = match ferx_search::allometry::AllometryOptions::from_config(&config) {
                Ok(o) => o,
                Err(e) => return Err(format!("ferx_allometry: {e}")),
            };
            let base = match config.load_base() {
                Ok(b) => b,
                Err(e) => return Err(format!("ferx_allometry: {e}")),
            };
            let run_options = config.run_options();
            (base, options, run_options)
        };

        // The R defaults mirror `AllometryOptions::default()`, so an argument left
        // alone leaves the engine's own value in place; only a stated one overrides
        // (and a config file's `[allometry]` section is overridden by nothing).
        if config_path.is_empty() {
            if !covariate.is_empty() {
                options.covariate = covariate.to_string();
            }
            if reference.is_finite() {
                options.reference = reference;
            }
            if !parameters.is_empty() {
                options.parameters = Some(parameters);
            }
            if !exponents.is_empty() {
                options.exponents = Some(exponents);
            }
            options.fixed = fixed;
            if lower.is_finite() {
                options.lower = lower;
            }
            if upper.is_finite() {
                options.upper = upper;
            }
        }
        if let Err(e) = options.validate() {
            return Err(format!("ferx_allometry: {e}"));
        }
        if retries >= 0 {
            run_options.n_starts = retries as usize + 1;
        }

        let scaling_columns = |scalings: &[ferx_search::allometry::Scaling]| {
            (
                scalings.iter().map(|s| s.parameter.clone()).collect::<Vec<String>>(),
                scalings.iter().map(|s| s.exponent).collect::<Vec<f64>>(),
                scalings.iter().map(|s| s.fixed).collect::<Vec<bool>>(),
                scalings
                    .iter()
                    .map(|s| s.theta.clone().unwrap_or_default())
                    .collect::<Vec<String>>(),
            )
        };

        if !fit {
            let built = match ferx_search::allometry::allometric_model(&base, &options) {
                Ok(b) => b,
                Err(e) => return Err(format!("ferx_allometry: {e}")),
            };
            let (parameter, exponent, is_fixed, theta) = scaling_columns(&built.scalings);
            return Ok(list!(
                parameter = parameter,
                exponent = exponent,
                fixed = is_fixed,
                theta = theta,
                covariate = options.covariate.clone(),
                reference = options.reference,
                model = built.model.render(),
                base_model = base.text.render(),
                data = base.prepared.data_path.clone(),
                notes = built.notes,
                fitted = false,
            )
            .into());
        }

        let cancel = CancelFlag::new();
        let mut base = base;
        base.prepared.parsed.fit_options.cancel = Some(cancel.clone());
        let dir = (!directory.is_empty()).then(|| std::path::PathBuf::from(directory));
        let threads = (threads > 0).then_some(threads as usize);
        let result = match run_search_cancellable(&cancel, None, || {
            ferx_search::allometry::run_allometry(
                &base,
                &options,
                ferx_search::allometry::AllometryRun {
                    dir: dir.clone(),
                    threads,
                    cancel: Some(cancel.clone()),
                    run_options: run_options.clone(),
                },
            )
        }) {
            Ok(r) => r,
            Err(e) => return Err(format!("ferx_allometry: {e}")),
        };

        let (parameter, exponent, is_fixed, theta) = scaling_columns(&result.scalings);
        let scaled_model = result.model.render();
        let scaled_fit: Robj = match &result.scaled.fit {
            Some(fit) => match search_final_fit(fit, &scaled_model, &base.prepared.data_path) {
                Ok(l) => l.into(),
                Err(e) => return Err(format!("ferx_allometry: {e}")),
            },
            None => NULL.into(),
        };
        let base_text = base.text.render();
        let base_fit: Robj = match &result.base.fit {
            Some(fit) => match search_final_fit(fit, &base_text, &base.prepared.data_path) {
                Ok(l) => l.into(),
                Err(e) => return Err(format!("ferx_allometry: {e}")),
            },
            None => NULL.into(),
        };

        Ok(list!(
            parameter = parameter,
            exponent = exponent,
            fixed = is_fixed,
            theta = theta,
            covariate = options.covariate.clone(),
            reference = options.reference,
            model = scaled_model,
            base_model = base_text,
            data = base.prepared.data_path.clone(),
            base_ofv = opt_f64(result.base.ofv),
            scaled_ofv = opt_f64(result.scaled.ofv),
            dofv = opt_f64(result.dofv()),
            base_converged = opt_bool_chr(result.base.converged),
            scaled_converged = opt_bool_chr(result.scaled.converged),
            base_passed = result.base.verdict.passed,
            scaled_passed = result.scaled.verdict.passed,
            base_failures = result.base.verdict.failures.clone(),
            scaled_failures = result.scaled.verdict.failures.clone(),
            base_fit = base_fit,
            scaled_fit = scaled_fit,
            directory = directory.to_string(),
            notes = result.notes.clone(),
            cancelled = result.cancelled,
            fitted = true,
        )
        .into())
    })
}

/// The columns of a modelsearch run's `models.csv`, in order, from the engine.
///
/// @return Character vector of column names
/// @keywords internal
#[extendr]
fn ferx_rust_modelsearch_columns() -> Vec<String> {
    entry(move || {
        Ok(ferx_search::modelsearch::MODEL_COLUMNS
            .iter()
            .map(|s| s.to_string())
            .collect())
    })
}

/// Structural PK model search - Pharmpy's `modelsearch`.
///
/// Takes either a `.ferxsearch` file (`config_path`) or the inline arguments,
/// which are rendered into one. Returns the model table in the engine's own
/// `MODEL_COLUMNS` order, every candidate's model text, the winning model and
/// its fit.
///
/// @param config_path Path to a `.ferxsearch` file, or `""` for the inline form
/// @param model_path Base model (inline form only)
/// @param data_path Dataset, or `""` to use the model's `[data]` block
/// @param mfl MFL search space, quoted verbatim (inline form only)
/// @param algorithm `"reduced_stepwise"`, `"exhaustive_stepwise"` or
///   `"exhaustive"`; `""` keeps the engine default
/// @param iiv_strategy `"absorption_delay"`, `"add_diagonal"` or `"no_add"`;
///   `""` keeps the engine default
/// @param rank `[rank] type`; `""` keeps the tool default (mixed BIC)
/// @param rank_cutoff `[rank] cutoff`; `NaN` keeps the default
/// @param threads Worker threads; `<= 0` lets the runner choose
/// @param retries Perturbed restarts per candidate; `< 0` keeps the default
/// @param resume Reuse the fits already journalled in `directory`
/// @param directory Where journals, `models.csv`, `models/<id>.ferx` and
///   `final.ferx` go; `""` keeps the run in memory
/// @param progress `0` silent, `1` the engine's layer progress on stderr, `2`
///   that and a line per candidate on R's stdout (#677)
/// @return Named list: the model-table columns, `structure` (the engine's own
///   rendering of each row's structure), the candidate model texts,
///   `final_model`, `final_fit`, `notes` and `cancelled`
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_modelsearch(
    config_path: &str,
    model_path: &str,
    data_path: &str,
    mfl: &str,
    algorithm: &str,
    iiv_strategy: &str,
    rank: &str,
    rank_cutoff: f64,
    threads: i32,
    retries: i32,
    resume: bool,
    directory: &str,
    progress: i32,
) -> Robj {
    entry(move || {
        let mut section = String::from("\n[modelsearch]\n");
        if !algorithm.is_empty() {
            section.push_str(&format!("algorithm = {}\n", toml_basic(algorithm)));
        }
        if !iiv_strategy.is_empty() {
            section.push_str(&format!("iiv_strategy = {}\n", toml_basic(iiv_strategy)));
        }
        let text = search_config_text(
            model_path,
            data_path,
            mfl,
            rank,
            rank_cutoff,
            threads,
            retries,
            resume,
            &section,
        );
        let inline_dir = std::env::current_dir().unwrap_or_else(|_| std::path::PathBuf::from("."));
        let config =
            match search_config_for_tool(config_path, &text, &inline_dir, threads, retries, resume) {
                Ok(c) => c,
                Err(e) => return Err(format!("ferx_modelsearch: {e}")),
            };
        // Both refusals happen before the dataset is read: a file whose keys this
        // tool cannot honour, and a space that is not a structural one - a
        // covariate file handed to modelsearch would otherwise search nothing and
        // report the base model as the winner.
        let options = match ferx_search::modelsearch::ModelsearchOptions::from_config(&config) {
            Ok(o) => o,
            Err(e) => return Err(format!("ferx_modelsearch: {e}")),
        };
        if let Err(e) = ferx_search::modelsearch::ModelsearchOptions::check_space(&config) {
            return Err(format!("ferx_modelsearch: {e}"));
        }
        let mut base = match config.load_base() {
            Ok(b) => b,
            Err(e) => return Err(format!("ferx_modelsearch: {e}")),
        };

        // One flag, two paths into the engine: `ModelsearchRun::cancel` stops the
        // layer loop, and the copy on `fit_options` unwinds the fits already in
        // flight (the same wiring `ferx_covsearch()` uses).
        let cancel = CancelFlag::new();
        base.prepared.parsed.fit_options.cancel = Some(cancel.clone());

        let dir = (!directory.is_empty()).then(|| std::path::PathBuf::from(directory));
        let log = SearchLog::new(progress);
        let report = |event: ferx_search::modelsearch::ModelsearchEvent| {
            use ferx_search::modelsearch::ModelsearchEvent as E;
            if log.off() {
                return;
            }
            match event {
                E::InputStarted => slog!(log, "Fitting the input model..."),
                E::BaseStarted => slog!(log, "Fitting the base model..."),
                E::BaseFinished { ofv, criterion } => {
                    slog!(log, "Base model: OFV {ofv:.3}, criterion {criterion:.3}")
                }
                E::LayerStarted { layer, candidates } => slog!(log, 
                    "Layer {layer}: fitting {candidates} candidate{}...",
                    if candidates == 1 { "" } else { "s" }
                ),
                E::LayerFinished { layer, best } => match best {
                    Some((id, criterion)) => {
                        slog!(log, "Layer {layer}: best {id} (criterion {criterion:.3})")
                    }
                    None => slog!(log, "Layer {layer}: no candidate passed the gate"),
                },
                E::CandidateFinished(c) => log.candidate(&c, None),
                // The event enum is #[non_exhaustive].
                _ => {}
            }
        };

        let result = match run_search_cancellable(&cancel, Some(&log), || {
            ferx_search::modelsearch::run_modelsearch(
                &config,
                &base,
                ferx_search::modelsearch::ModelsearchRun {
                    dir: dir.clone(),
                    threads: config.run.threads,
                    cancel: Some(cancel.clone()),
                    progress: Some(&report),
                },
            )
        }) {
            Ok(r) => r,
            Err(e) => return Err(format!("ferx_modelsearch: {e}")),
        };

        // The model table, column for column as `MODEL_COLUMNS` orders it.
        let n = result.rows.len();
        let mut id = Vec::with_capacity(n);
        let mut parent = Vec::with_capacity(n);
        let mut layer = Vec::with_capacity(n);
        let mut path = Vec::with_capacity(n);
        let mut absorption = Vec::with_capacity(n);
        let mut peripherals = Vec::with_capacity(n);
        let mut transits = Vec::with_capacity(n);
        let mut lagtime = Vec::with_capacity(n);
        let mut n_parameters = Vec::with_capacity(n);
        let mut ofv = Vec::with_capacity(n);
        let mut criterion = Vec::with_capacity(n);
        let mut d_criterion = Vec::with_capacity(n);
        let mut rank_col = Vec::with_capacity(n);
        let mut converged = Vec::with_capacity(n);
        let mut passed = Vec::with_capacity(n);
        let mut failures = Vec::with_capacity(n);
        let mut error = Vec::with_capacity(n);
        let mut seconds = Vec::with_capacity(n);
        let mut selected = Vec::with_capacity(n);
        let mut continued = Vec::with_capacity(n);
        let mut reused = Vec::with_capacity(n);
        let mut structure = Vec::with_capacity(n);
        for r in &result.rows {
            id.push(r.id.clone());
            parent.push(r.parent.clone().unwrap_or_default());
            layer.push(r.layer as i32);
            path.push(
                r.path
                    .iter()
                    .map(|k| k.to_string())
                    .collect::<Vec<_>>()
                    .join(";"),
            );
            absorption.push(r.structure.absorption.label().to_string());
            peripherals.push(r.structure.peripherals as i32);
            // `0` when the drug is absorbed first-order, `N` for the estimated
            // count - the same three spellings `models.csv` writes.
            transits.push(match r.structure.transits {
                None => "0".to_string(),
                Some(t) => t.to_string(),
            });
            lagtime.push(if r.structure.lagtime { "ON" } else { "OFF" }.to_string());
            n_parameters.push(opt_f64(r.n_parameters.map(|v| v as f64)));
            ofv.push(opt_f64(r.ofv));
            criterion.push(r.criterion);
            d_criterion.push(opt_f64(r.d_criterion));
            rank_col.push(opt_f64(r.rank.map(|v| v as f64)));
            converged.push(opt_bool_chr(r.converged));
            passed.push(r.passed);
            failures.push(r.failures.join("; "));
            error.push(
                r.error
                    .as_ref()
                    .map(|e| e.message.clone())
                    .unwrap_or_default(),
            );
            seconds.push(r.seconds);
            selected.push(r.selected);
            continued.push(r.continued);
            reused.push(r.reused);
            structure.push(ferx_search::modelsearch::structure_label(&r.structure));
        }

        // Every candidate's text, so a user can read or refit the model the table
        // ranked second without re-running the search.
        let model_id: Vec<String> = result.models.keys().cloned().collect();
        let model_text: Vec<String> = result.models.values().map(|m| m.render()).collect();

        let final_model = result.final_model.render();
        let final_fit: Robj = match &result.final_fit {
            Some(fit) => match search_final_fit(fit, &final_model, &base.prepared.data_path) {
                Ok(l) => l.into(),
                Err(e) => return Err(format!("ferx_modelsearch: {e}")),
            },
            None => NULL.into(),
        };
        let base_row_ofv = result
            .row(&result.base_id)
            .and_then(|r| r.ofv)
            .unwrap_or(f64::NAN);
        let base_criterion = result
            .row(&result.base_id)
            .map(|r| r.criterion)
            .unwrap_or(f64::NAN);

        Ok(list!(
            id = id,
            parent = parent,
            layer = layer,
            path = path,
            absorption = absorption,
            peripherals = peripherals,
            transits = transits,
            lagtime = lagtime,
            n_parameters = n_parameters,
            ofv = ofv,
            criterion = criterion,
            d_criterion = d_criterion,
            rank = rank_col,
            converged = converged,
            passed = passed,
            failures = failures,
            error = error,
            seconds = seconds,
            selected = selected,
            continued = continued,
            reused = reused,
            structure = structure,
            model_id = model_id,
            model_text = model_text,
            input_model = result.input_model.render(),
            base_id = result.base_id.clone(),
            base_structure = ferx_search::modelsearch::structure_label(&result.base_structure),
            base_ofv = base_row_ofv,
            base_criterion = base_criterion,
            final_id = result.final_id.clone(),
            final_model = final_model,
            final_criterion = result.final_criterion,
            final_fit = final_fit,
            n_layers = result.n_layers() as i32,
            criterion_label = result.criterion.label().to_string(),
            algorithm = options.algorithm.label().to_string(),
            iiv_strategy = options.iiv_strategy.label().to_string(),
            summary = ferx_search::modelsearch::render_summary(&result),
            directory = directory.to_string(),
            // The base model as the config resolved it, so the R object names the
            // same file in both entry forms.
            model = config.base.to_string_lossy().into_owned(),
            data = base.prepared.data_path.clone(),
            notes = result.notes.clone(),
            cancelled = result.cancelled,
        )
        .into())
    })
}

/// The columns of a residual-error run's `steps.csv`, in order, from the engine.
///
/// @return Character vector of column names
/// @keywords internal
#[extendr]
fn ferx_rust_ruvsearch_columns() -> Vec<String> {
    entry(move || {
        Ok(ferx_search::ruvsearch::STEP_COLUMNS
            .iter()
            .map(|s| s.to_string())
            .collect())
    })
}

/// The columns of a covariate run's `steps.csv`, in order, from the engine.
///
/// Both stepwise tools write a file called `steps.csv`; the two column lists
/// are what tells one apart from the other when a directory is read back.
///
/// @return Character vector of column names
/// @keywords internal
#[extendr]
fn ferx_rust_covsearch_columns() -> Vec<String> {
    entry(move || {
        Ok(ferx_search::covsearch::STEP_COLUMNS
            .iter()
            .map(|s| s.to_string())
            .collect())
    })
}

/// Residual-error model search - Pharmpy's `ruvsearch`.
///
/// Takes either a `.ferxsearch` file (`config_path`) or the inline arguments,
/// which are rendered into one. There is no search space: the candidates are
/// the four residual-error families, narrowed by `skip`.
///
/// @param config_path Path to a `.ferxsearch` file, or `""` for the inline form
/// @param model_path Base model (inline form only)
/// @param data_path Dataset, or `""` to use the model's `[data]` block
/// @param groups Time-after-dose bins; `<= 0` keeps the engine default (4)
/// @param p_value Likelihood-ratio level; `NaN` keeps the default (0.001)
/// @param skip Families never tested (`IIV_on_RUV`, `power`, `combined`,
///   `time_varying`); empty keeps the default (none)
/// @param max_iter Iterations, 1-3; `<= 0` keeps the default (3)
/// @param cwres_prescreen Screen on the parent's CWRES first: `1` on, `0` off,
///   `-1` unset
/// @param threads Worker threads; `<= 0` lets the runner choose
/// @param retries Perturbed restarts per candidate; `< 0` keeps the default
/// @param resume Reuse the fits already journalled in `directory`
/// @param directory Where journals, `steps.csv`, `models/<id>.ferx` and
///   `final.ferx` go; `""` keeps the run in memory
/// @param progress `0` silent, `1` the engine's iteration progress on stderr, `2`
///   that and a line per candidate on R's stdout (#677)
/// @return Named list: the step-table columns, `family` and `note` beside
///   them, every candidate's model text, `final_model`, `final_fit`, the
///   options as the engine read them, `notes` and `cancelled`
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_ruvsearch(
    config_path: &str,
    model_path: &str,
    data_path: &str,
    groups: i32,
    p_value: f64,
    skip: Vec<String>,
    max_iter: i32,
    cwres_prescreen: i32,
    threads: i32,
    retries: i32,
    resume: bool,
    directory: &str,
    progress: i32,
) -> Robj {
    entry(move || {
        let mut section = String::from("\n[ruvsearch]\n");
        if groups > 0 {
            section.push_str(&format!("groups = {groups}\n"));
        }
        if p_value.is_finite() {
            section.push_str(&format!("p_value = {p_value}\n"));
        }
        if !skip.is_empty() {
            let items: Vec<String> = skip.iter().map(|s| toml_basic(s)).collect();
            section.push_str(&format!("skip = [{}]\n", items.join(", ")));
        }
        if max_iter > 0 {
            section.push_str(&format!("max_iter = {max_iter}\n"));
        }
        if cwres_prescreen >= 0 {
            section.push_str(&format!("cwres_prescreen = {}\n", cwres_prescreen == 1));
        }
        let text = search_config_text(
            model_path,
            data_path,
            "",
            "",
            f64::NAN,
            threads,
            retries,
            resume,
            &section,
        );
        let inline_dir = std::env::current_dir().unwrap_or_else(|_| std::path::PathBuf::from("."));
        let config =
            match search_config_for_tool(config_path, &text, &inline_dir, threads, retries, resume) {
                Ok(c) => c,
                Err(e) => return Err(format!("ferx_ruvsearch: {e}")),
            };
        // Before the dataset is read: a file whose keys this tool cannot honour - a
        // `[space]`, or a `[rank]` asking for a BIC, which ruvsearch does not
        // select on - is refused by name rather than ignored.
        let options = match ferx_search::ruvsearch::RuvsearchOptions::from_config(&config) {
            Ok(o) => o,
            Err(e) => return Err(format!("ferx_ruvsearch: {e}")),
        };
        let mut base = match config.load_base() {
            Ok(b) => b,
            Err(e) => return Err(format!("ferx_ruvsearch: {e}")),
        };

        // One flag, two paths into the engine: `RuvsearchRun::cancel` stops the
        // iteration loop, and the copy on `fit_options` unwinds the fits already in
        // flight (the same wiring `ferx_covsearch()` uses).
        let cancel = CancelFlag::new();
        base.prepared.parsed.fit_options.cancel = Some(cancel.clone());

        let dir = (!directory.is_empty()).then(|| std::path::PathBuf::from(directory));
        let log = SearchLog::new(progress);
        let report = |event: ferx_search::ruvsearch::RuvsearchEvent| {
            use ferx_search::ruvsearch::RuvsearchEvent as E;
            if log.off() {
                return;
            }
            match event {
                E::InputStarted => slog!(log, "Fitting the input model..."),
                E::InputFinished { ofv } => slog!(log, "Input model: OFV {ofv:.3}"),
                E::BaseStarted => slog!(log, "Fitting the proportional base..."),
                E::BaseFinished { ofv } => slog!(log, "Proportional base: OFV {ofv:.3}"),
                E::IterationStarted {
                    iteration,
                    candidates,
                    screening,
                } => slog!(log, 
                    "Iteration {iteration}: fitting {candidates} {}candidate{}...",
                    if screening { "screening " } else { "" },
                    if candidates == 1 { "" } else { "s" }
                ),
                E::Screened { iteration, feature } => match feature {
                    Some(f) => slog!(log, "Iteration {iteration}: pre-screen picked {}", f.label()),
                    None => slog!(log, "Iteration {iteration}: pre-screen found nothing to refit"),
                },
                E::IterationFinished {
                    iteration,
                    selected,
                } => match selected {
                    Some((f, ofv)) => slog!(log, 
                        "Iteration {iteration}: accepted {} (OFV {ofv:.3})",
                        f.label()
                    ),
                    None => slog!(log, "Iteration {iteration}: nothing accepted"),
                },
                E::Reverted { to, ofv } => {
                    slog!(log, "Final comparison returned the {to} model (OFV {ofv:.3})")
                }
                E::CandidateFinished(c) => log.candidate(&c, None),
                // The event enum is #[non_exhaustive].
                _ => {}
            }
        };

        let result = match run_search_cancellable(&cancel, Some(&log), || {
            ferx_search::ruvsearch::run_ruvsearch(
                &config,
                &base,
                ferx_search::ruvsearch::RuvsearchRun {
                    dir: dir.clone(),
                    threads: config.run.threads,
                    cancel: Some(cancel.clone()),
                    progress: Some(&report),
                },
            )
        }) {
            Ok(r) => r,
            Err(e) => return Err(format!("ferx_ruvsearch: {e}")),
        };

        // The step table, column for column as `STEP_COLUMNS` orders it, with the
        // feature's family and the note beside them.
        let n = result.rows.len();
        let mut iteration = Vec::with_capacity(n);
        let mut candidate = Vec::with_capacity(n);
        let mut feature = Vec::with_capacity(n);
        let mut family = Vec::with_capacity(n);
        let mut screened = Vec::with_capacity(n);
        let mut parent_ofv = Vec::with_capacity(n);
        let mut ofv = Vec::with_capacity(n);
        let mut dofv = Vec::with_capacity(n);
        let mut df = Vec::with_capacity(n);
        let mut p_value_col = Vec::with_capacity(n);
        let mut alpha = Vec::with_capacity(n);
        let mut significant = Vec::with_capacity(n);
        let mut cwres_dofv = Vec::with_capacity(n);
        let mut selected = Vec::with_capacity(n);
        let mut converged = Vec::with_capacity(n);
        let mut passed = Vec::with_capacity(n);
        let mut failures = Vec::with_capacity(n);
        let mut note = Vec::with_capacity(n);
        let mut seconds = Vec::with_capacity(n);
        for r in &result.rows {
            iteration.push(r.iteration as i32);
            candidate.push(r.candidate.clone());
            feature.push(r.feature.map(|f| f.label()).unwrap_or_default());
            family.push(
                r.feature
                    .map(|f| f.family().label().to_string())
                    .unwrap_or_default(),
            );
            screened.push(r.screened);
            parent_ofv.push(r.parent_ofv);
            ofv.push(opt_f64(r.ofv));
            dofv.push(opt_f64(r.lrt.map(|t| t.dofv)));
            df.push(opt_f64(r.lrt.map(|t| t.df as f64)));
            p_value_col.push(opt_f64(r.lrt.map(|t| t.p_value)));
            alpha.push(opt_f64(r.lrt.map(|t| t.alpha)));
            significant.push(opt_bool_chr(r.lrt.map(|t| t.significant)));
            cwres_dofv.push(opt_f64(r.cwres_dofv));
            selected.push(r.selected);
            converged.push(opt_bool_chr(r.converged));
            passed.push(r.passed);
            // The engine's own fallback, so the column reads as `steps.csv` does: a
            // row with no gate failure but a reason it could not be compared says
            // so in the same column. `note` carries that reason on its own.
            failures.push(if r.failures.is_empty() {
                r.note.clone().unwrap_or_default()
            } else {
                r.failures.join("; ")
            });
            note.push(r.note.clone().unwrap_or_default());
            seconds.push(r.seconds);
        }

        // Every candidate's text, so a form the search rejected can still be read
        // or refitted without re-running anything.
        let model_id: Vec<String> = result.models.keys().cloned().collect();
        let model_text: Vec<String> = result.models.values().map(|m| m.render()).collect();

        let final_model = result.final_model.render();
        let final_fit: Robj = match &result.final_fit {
            Some(fit) => match search_final_fit(fit, &final_model, &base.prepared.data_path) {
                Ok(l) => l.into(),
                Err(e) => return Err(format!("ferx_ruvsearch: {e}")),
            },
            None => NULL.into(),
        };

        Ok(list!(
            iteration = iteration,
            candidate = candidate,
            feature = feature,
            family = family,
            screened = screened,
            parent_ofv = parent_ofv,
            ofv = ofv,
            dofv = dofv,
            df = df,
            p_value = p_value_col,
            alpha = alpha,
            significant = significant,
            cwres_dofv = cwres_dofv,
            selected = selected,
            converged = converged,
            passed = passed,
            failures = failures,
            note = note,
            seconds = seconds,
            model_id = model_id,
            model_text = model_text,
            input_model = result.input_model.render(),
            input_ofv = result.input_ofv,
            base_id = result.base_id.clone(),
            base_ofv = result.base_ofv,
            final_id = result.final_id.clone(),
            final_model = final_model,
            final_ofv = result.final_ofv,
            final_fit = final_fit,
            final_features = result
                .features
                .iter()
                .map(|f| f.label())
                .collect::<Vec<_>>(),
            final_families = result
                .features
                .iter()
                .map(|f| f.family().label().to_string())
                .collect::<Vec<_>>(),
            n_iterations = result.n_iterations() as i32,
            opt_groups = options.groups as i32,
            opt_p_value = options.p_value,
            opt_skip = options
                .skip
                .iter()
                .map(|f| f.label().to_string())
                .collect::<Vec<_>>(),
            opt_max_iter = options.max_iter as i32,
            opt_cwres_prescreen = options.cwres_prescreen,
            opt_cutoff = options.cutoff(),
            summary = ferx_search::ruvsearch::render_summary(&result),
            directory = directory.to_string(),
            // The base model as the config resolved it, so the R object names the
            // same file in both entry forms.
            model = config.base.to_string_lossy().into_owned(),
            data = base.prepared.data_path.clone(),
            notes = result.notes.clone(),
            cancelled = result.cancelled,
        )
        .into())
    })
}

// ---------------------------------------------------------------------------
//  Model-space search: the variability-structure tools (ferx-r #337)
// ---------------------------------------------------------------------------
//
// iivsearch and iovsearch, over `ferx_search::iivsearch` / `ferx_search::
// iovsearch` (ferx-core #1183). Both follow the two rules the tools above
// hold to - one grammar, and the engine's own table - and add a third that is
// particular to a variability search:
//
//  3. **The rows are labelled with the model's own random-effect names.** The
//     engine's structure is written in *parameter* names (`[CL,V]+[KA]`),
//     which is Pharmpy's spelling and what `models.csv` carries. ferx's output
//     convention (AGENTS.md) is the declared eta / kappa name - `ETA_CL`,
//     `KAPPA_CL` - so every row carries the labels beside the parameter names,
//     read off the *candidate's own text*: a model that calls its eta
//     something other than `ETA_<P>` is labelled as it is written, never as R
//     would have guessed.

/// The declared eta and kappa of a model, by the parameter carrying them.
///
/// Read with the engine's own `VariabilityText`, which is what the search
/// itself uses to decide where a model stands, so the labels and the edits
/// cannot disagree about which eta belongs to which parameter. A parameter the
/// reader cannot resolve is simply absent from the map; the R side renders
/// those as `OMEGA(i,i)` / `KAPPA<i>`, the fallback the label convention
/// names.
fn variability_labels(
    text: &ferx_core::edit::ModelText,
) -> (
    std::collections::BTreeMap<String, String>,
    std::collections::BTreeMap<String, String>,
) {
    let mut etas = std::collections::BTreeMap::new();
    let mut kappas = std::collections::BTreeMap::new();
    if let Ok(v) = ferx_core::edit::VariabilityText::read(text) {
        for p in &v.parameters {
            if let Some(eta) = &p.eta {
                etas.insert(p.name.clone(), eta.clone());
            }
            if let Some(kappa) = &p.kappa {
                kappas.insert(p.name.clone(), kappa.clone());
            }
        }
    }
    (etas, kappas)
}

/// The `OMEGA(i,i)` fallback of the label convention: what an eta is called
/// when the model does not name it. `i` is the eta's place in the structure it
/// belongs to, which is the only ordering an unnamed eta has.
fn omega_fallback(i: usize) -> String {
    format!("OMEGA({i},{i})")
}

/// The `KAPPA<i>` fallback, the kappa half of the same convention.
fn kappa_fallback(i: usize) -> String {
    format!("KAPPA{i}")
}

/// One label per member, in the member list's own order: the model's declared
/// random-effect name, and the positional fallback only where the model does
/// not name one.
fn resolved_labels(
    members: &[String],
    labels: &std::collections::BTreeMap<String, String>,
    fallback: fn(usize) -> String,
) -> Vec<String> {
    members
        .iter()
        .enumerate()
        .map(|(i, p)| match labels.get(p) {
            Some(name) if !name.is_empty() => name.clone(),
            _ => fallback(i + 1),
        })
        .collect()
}

/// `[ETA_CL,ETA_V]+[ETA_KA]`: the shape the engine's `description()` writes,
/// with each parameter replaced by the random effect the model declares for it.
fn labelled_family(members: &[String], blocks: &[Vec<String>], labels: &[String]) -> String {
    let label = |p: &String| match members.iter().position(|m| m == p) {
        Some(i) => labels[i].clone(),
        None => p.clone(),
    };
    let mut parts: Vec<String> = blocks
        .iter()
        .map(|b| format!("[{}]", b.iter().map(label).collect::<Vec<_>>().join(",")))
        .collect();
    for p in members {
        if !blocks.iter().any(|b| b.contains(p)) {
            parts.push(format!("[{}]", label(p)));
        }
    }
    parts.join("+")
}

/// [`labelled_family`] in the spelling `IovStructure::description()` uses.
///
/// The two engine renderings of an *empty* family differ: `IivStructure::
/// description()` writes the empty string, while the `IIV(...);IOV(...)` of an
/// iovsearch writes `[]` inside the parentheses. The labelled column sits
/// beside `description` and has to be the same structure in other names, so it
/// follows whichever of the two it is paired with - a base model carrying no
/// kappa must read `IOV([])` in both columns, not `IOV([])` in one and `IOV()`
/// in the other (#351 review).
fn labelled_iov_family(members: &[String], blocks: &[Vec<String>], labels: &[String]) -> String {
    if members.is_empty() {
        return "[]".to_string();
    }
    labelled_family(members, blocks, labels)
}

/// The labels of a block list: `,` within a block, `;` between them - parallel
/// to the engine's `blocks` / `kappa_blocks` column.
fn block_labels_of(members: &[String], blocks: &[Vec<String>], labels: &[String]) -> String {
    blocks
        .iter()
        .map(|b| {
            b.iter()
                .map(|p| match members.iter().position(|m| m == p) {
                    Some(i) => labels[i].clone(),
                    None => p.clone(),
                })
                .collect::<Vec<_>>()
                .join(",")
        })
        .collect::<Vec<_>>()
        .join(";")
}

/// The columns of a variability run's `models.csv`, in order, from the engine.
///
/// @return Character vector of column names
/// @keywords internal
#[extendr]
fn ferx_rust_iivsearch_columns() -> Vec<String> {
    entry(move || {
        Ok(ferx_search::iivsearch::MODEL_COLUMNS
            .iter()
            .map(|s| s.to_string())
            .collect())
    })
}

/// The columns of an inter-occasion run's `models.csv`, in order, from the
/// engine.
///
/// Three tools write a file called `models.csv`; the column lists are what
/// tells them apart when a directory is read back.
///
/// @return Character vector of column names
/// @keywords internal
#[extendr]
fn ferx_rust_iovsearch_columns() -> Vec<String> {
    entry(move || {
        Ok(ferx_search::iovsearch::MODEL_COLUMNS
            .iter()
            .map(|s| s.to_string())
            .collect())
    })
}

/// Variability-structure search - Pharmpy's `iivsearch`.
///
/// Takes either a `.ferxsearch` file (`config_path`) or the inline arguments,
/// which are rendered into one. Returns the model table in the engine's own
/// `MODEL_COLUMNS` order with the declared eta labels beside it, the per-step
/// rankings (the two stages stay two stages), every candidate's model text,
/// the winning model and its fit.
///
/// @param config_path Path to a `.ferxsearch` file, or `""` for the inline form
/// @param model_path Base model (inline form only)
/// @param data_path Dataset, or `""` to use the model's `[data]` block
/// @param mfl MFL search space (`IIV` / `COVARIANCE` statements), quoted
///   verbatim (inline form only)
/// @param algorithm `"top_down_exhaustive"`, `"bottom_up_stepwise"`,
///   `"simultaneous_stepwise"` or `"skip"`; `""` keeps the engine default
/// @param correlation_algorithm `"top_down_exhaustive"` or `"skip"`; `""`
///   keeps the engine's derivation
/// @param as_fullblock A bottom-up candidate blocks every eta it carries:
///   `1` on, `0` off, `-1` unset
/// @param block_retries Extra starts per eta beyond two in the largest block;
///   `< 0` keeps the engine default
/// @param rank `[rank] type`; `""` keeps the tool default (the BIC(iiv))
/// @param rank_cutoff `[rank] cutoff`; `NaN` keeps the default
/// @param threads Worker threads; `<= 0` lets the runner choose
/// @param retries Perturbed restarts per candidate; `< 0` keeps the default
/// @param resume Reuse the fits already journalled in `directory`
/// @param directory Where journals, `models.csv`, `models/<id>.ferx` and
///   `final.ferx` go; `""` keeps the run in memory
/// @param progress `0` silent, `1` the engine's step progress on stderr, `2`
///   that and a line per candidate on R's stdout (#677)
/// @return Named list: the model-table columns, the label columns, the
///   per-step ranking columns, the candidate model texts, `final_model`,
///   `final_fit`, the options as the engine read them, `notes` and `cancelled`
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_iivsearch(
    config_path: &str,
    model_path: &str,
    data_path: &str,
    mfl: &str,
    algorithm: &str,
    correlation_algorithm: &str,
    as_fullblock: i32,
    block_retries: i32,
    rank: &str,
    rank_cutoff: f64,
    threads: i32,
    retries: i32,
    resume: bool,
    directory: &str,
    progress: i32,
) -> Robj {
    entry(move || {
        let mut section = String::from("\n[iivsearch]\n");
        if !algorithm.is_empty() {
            section.push_str(&format!("algorithm = {}\n", toml_basic(algorithm)));
        }
        if !correlation_algorithm.is_empty() {
            section.push_str(&format!(
                "correlation_algorithm = {}\n",
                toml_basic(correlation_algorithm)
            ));
        }
        if as_fullblock >= 0 {
            section.push_str(&format!("as_fullblock = {}\n", as_fullblock == 1));
        }
        if block_retries >= 0 {
            section.push_str(&format!("block_retries = {block_retries}\n"));
        }
        let text = search_config_text(
            model_path,
            data_path,
            mfl,
            rank,
            rank_cutoff,
            threads,
            retries,
            resume,
            &section,
        );
        let inline_dir = std::env::current_dir().unwrap_or_else(|_| std::path::PathBuf::from("."));
        let config =
            match search_config_for_tool(config_path, &text, &inline_dir, threads, retries, resume) {
                Ok(c) => c,
                Err(e) => return Err(format!("ferx_iivsearch: {e}")),
            };
        // Before the dataset is read: a file whose `[iivsearch]` keys contradict
        // one another, or that names no variability space at all, is refused by
        // name rather than searching nothing and reporting the input as the winner.
        let options = match ferx_search::iivsearch::IivsearchOptions::from_config(&config) {
            Ok(o) => o,
            Err(e) => return Err(format!("ferx_iivsearch: {e}")),
        };
        let mut base = match config.load_base() {
            Ok(b) => b,
            Err(e) => return Err(format!("ferx_iivsearch: {e}")),
        };

        // One flag, two paths into the engine: `IivsearchRun::cancel` stops the
        // step loop, and the copy on `fit_options` unwinds the fits already in
        // flight (the same wiring `ferx_covsearch()` uses).
        let cancel = CancelFlag::new();
        base.prepared.parsed.fit_options.cancel = Some(cancel.clone());

        let dir = (!directory.is_empty()).then(|| std::path::PathBuf::from(directory));
        let log = SearchLog::new(progress);
        let report = |event: ferx_search::iivsearch::IivsearchEvent| {
            use ferx_search::iivsearch::IivsearchEvent as E;
            if log.off() {
                return;
            }
            match event {
                E::InputStarted => slog!(log, "Fitting the input model..."),
                E::InputFinished { ofv, criterion } => {
                    slog!(log, "Input model: OFV {ofv:.3}, criterion {criterion:.3}")
                }
                E::BaseStarted => slog!(log, "Fitting the base model..."),
                E::BaseFinished { ofv, criterion } => {
                    slog!(log, "Base model: OFV {ofv:.3}, criterion {criterion:.3}")
                }
                E::StepStarted {
                    step,
                    kind,
                    candidates,
                } => slog!(log, 
                    "Step {step} ({}): fitting {candidates} candidate{}...",
                    kind.label(),
                    if candidates == 1 { "" } else { "s" }
                ),
                E::StepFinished {
                    step,
                    best,
                    improved,
                } => slog!(log, 
                    "Step {step}: {} {} (criterion {:.3})",
                    if improved { "best" } else { "kept" },
                    best.0,
                    best.1
                ),
                E::Reverted { criterion } => {
                    slog!(log, "Final comparison returned the input model (criterion {criterion:.3})")
                }
                E::CandidateFinished(c) => log.candidate(&c, None),
                // The event enum is #[non_exhaustive].
                _ => {}
            }
        };

        let result = match run_search_cancellable(&cancel, Some(&log), || {
            ferx_search::iivsearch::run_iivsearch(
                &config,
                &base,
                ferx_search::iivsearch::IivsearchRun {
                    dir: dir.clone(),
                    threads: config.run.threads,
                    cancel: Some(cancel.clone()),
                    progress: Some(&report),
                },
            )
        }) {
            Ok(r) => r,
            Err(e) => return Err(format!("ferx_iivsearch: {e}")),
        };

        // The model table, column for column as `MODEL_COLUMNS` orders it, with
        // the declared eta labels beside the parameter names.
        let n = result.rows.len();
        let mut id = Vec::with_capacity(n);
        let mut parent = Vec::with_capacity(n);
        let mut step = Vec::with_capacity(n);
        let mut description = Vec::with_capacity(n);
        let mut etas = Vec::with_capacity(n);
        let mut blocks = Vec::with_capacity(n);
        let mut n_parameters = Vec::with_capacity(n);
        let mut ofv = Vec::with_capacity(n);
        let mut criterion = Vec::with_capacity(n);
        let mut d_criterion = Vec::with_capacity(n);
        let mut rank_col = Vec::with_capacity(n);
        let mut converged = Vec::with_capacity(n);
        let mut passed = Vec::with_capacity(n);
        let mut failures = Vec::with_capacity(n);
        let mut error = Vec::with_capacity(n);
        let mut starts = Vec::with_capacity(n);
        let mut seconds = Vec::with_capacity(n);
        let mut selected = Vec::with_capacity(n);
        let mut step_kind = Vec::with_capacity(n);
        let mut eta_labels = Vec::with_capacity(n);
        let mut block_labels = Vec::with_capacity(n);
        let mut structure = Vec::with_capacity(n);
        for r in &result.rows {
            // The labels come from the row's *own* model, which is the only text
            // that says what this candidate calls its eta - the base model's would
            // be silent about an eta this candidate added.
            let declared = result
                .models
                .get(&r.id)
                .map(|m| variability_labels(m).0)
                .unwrap_or_default();
            let labels = resolved_labels(&r.structure.etas, &declared, omega_fallback);
            id.push(r.id.clone());
            parent.push(r.parent.clone().unwrap_or_default());
            step.push(r.step as i32);
            description.push(r.structure.description());
            etas.push(r.structure.etas.join(";"));
            blocks.push(
                r.structure
                    .blocks
                    .iter()
                    .map(|b| b.join(","))
                    .collect::<Vec<_>>()
                    .join(";"),
            );
            n_parameters.push(opt_f64(r.n_parameters.map(|v| v as f64)));
            ofv.push(opt_f64(r.ofv));
            criterion.push(r.criterion);
            d_criterion.push(opt_f64(r.d_criterion));
            rank_col.push(opt_f64(r.rank.map(|v| v as f64)));
            converged.push(opt_bool_chr(r.converged));
            passed.push(r.passed);
            failures.push(r.failures.join("; "));
            error.push(
                r.error
                    .as_ref()
                    .map(|e| e.message.clone())
                    .unwrap_or_default(),
            );
            starts.push(r.starts as i32);
            seconds.push(r.seconds);
            selected.push(r.selected);
            // The stage the row belongs to, from the step it was fitted in: the
            // number of eta and the block structure are two stages, and a table
            // that lost which is which would report a search it did not run.
            step_kind.push(
                result
                    .steps
                    .iter()
                    .find(|s| s.step == r.step)
                    .map(|s| s.kind.label().to_string())
                    .unwrap_or_default(),
            );
            eta_labels.push(labels.join(";"));
            block_labels.push(block_labels_of(
                &r.structure.etas,
                &r.structure.blocks,
                &labels,
            ));
            structure.push(labelled_family(
                &r.structure.etas,
                &r.structure.blocks,
                &labels,
            ));
        }

        // The per-step rankings, one row per model ranked in a step: the stage,
        // its parent, and where each model placed within it.
        let mut s_step = Vec::new();
        let mut s_kind = Vec::new();
        let mut s_parent = Vec::new();
        let mut s_id = Vec::new();
        let mut s_criterion = Vec::new();
        let mut s_d_criterion = Vec::new();
        let mut s_rank = Vec::new();
        let mut s_best = Vec::new();
        for summary in &result.steps {
            for r in &summary.ranked {
                s_step.push(summary.step as i32);
                s_kind.push(summary.kind.label().to_string());
                s_parent.push(summary.parent.clone());
                s_id.push(r.id.clone());
                s_criterion.push(r.criterion);
                s_d_criterion.push(opt_f64(r.d_criterion));
                s_rank.push(opt_f64(r.rank.map(|v| v as f64)));
                s_best.push(r.id == summary.best);
            }
        }

        // Every candidate's text, so a structure the search rejected can be read
        // or refitted without re-running it.
        let model_id: Vec<String> = result.models.keys().cloned().collect();
        let model_text: Vec<String> = result.models.values().map(|m| m.render()).collect();

        let final_model = result.final_model.render();
        let final_labels = resolved_labels(
            &result.final_structure.etas,
            &variability_labels(&result.final_model).0,
            omega_fallback,
        );
        let input_labels = resolved_labels(
            &result.input_structure.etas,
            &variability_labels(&result.input_model).0,
            omega_fallback,
        );
        let final_fit: Robj = match &result.final_fit {
            Some(fit) => match search_final_fit(fit, &final_model, &base.prepared.data_path) {
                Ok(l) => l.into(),
                Err(e) => return Err(format!("ferx_iivsearch: {e}")),
            },
            None => NULL.into(),
        };
        let base_row_ofv = result
            .row(&result.base_id)
            .and_then(|r| r.ofv)
            .unwrap_or(f64::NAN);
        let base_criterion = result
            .row(&result.base_id)
            .map(|r| r.criterion)
            .unwrap_or(f64::NAN);

        Ok(list!(
            id = id,
            parent = parent,
            step = step,
            description = description,
            etas = etas,
            blocks = blocks,
            n_parameters = n_parameters,
            ofv = ofv,
            criterion = criterion,
            d_criterion = d_criterion,
            rank = rank_col,
            converged = converged,
            passed = passed,
            failures = failures,
            error = error,
            starts = starts,
            seconds = seconds,
            selected = selected,
            step_kind = step_kind,
            eta_labels = eta_labels,
            block_labels = block_labels,
            structure = structure,
            s_step = s_step,
            s_kind = s_kind,
            s_parent = s_parent,
            s_id = s_id,
            s_criterion = s_criterion,
            s_d_criterion = s_d_criterion,
            s_rank = s_rank,
            s_best = s_best,
            model_id = model_id,
            model_text = model_text,
            input_model = result.input_model.render(),
            input_description = result.input_structure.description(),
            input_structure = labelled_family(
                &result.input_structure.etas,
                &result.input_structure.blocks,
                &input_labels
            ),
            base_id = result.base_id.clone(),
            base_ofv = base_row_ofv,
            base_criterion = base_criterion,
            final_id = result.final_id.clone(),
            final_model = final_model,
            final_description = result.final_structure.description(),
            final_structure = labelled_family(
                &result.final_structure.etas,
                &result.final_structure.blocks,
                &final_labels
            ),
            final_etas = final_labels.clone(),
            final_blocks = block_labels_of(
                &result.final_structure.etas,
                &result.final_structure.blocks,
                &final_labels
            ),
            final_criterion = result.final_criterion,
            final_fit = final_fit,
            n_steps = result.steps.len() as i32,
            criterion_label = result.criterion.label().to_string(),
            algorithm = options.algorithm.label().to_string(),
            correlation_algorithm = options
                .correlation_algorithm
                .map(|c| c.label().to_string())
                .unwrap_or_default(),
            block_stage = options.block_stage(),
            as_fullblock = options.as_fullblock,
            block_retries = options.block_retries as i32,
            starts_base = options.starts as i32,
            opt_cutoff = opt_f64(options.cutoff),
            summary = ferx_search::iivsearch::render_summary(&result),
            directory = directory.to_string(),
            // The base model as the config resolved it, so the R object names the
            // same file in both entry forms.
            model = config.base.to_string_lossy().into_owned(),
            data = base.prepared.data_path.clone(),
            notes = result.notes.clone(),
            cancelled = result.cancelled,
        )
        .into())
    })
}

/// Inter-occasion variability search - Pharmpy's `iovsearch`.
///
/// Takes either a `.ferxsearch` file (`config_path`) or the inline arguments,
/// which are rendered into one. Returns the model table in the engine's own
/// `MODEL_COLUMNS` order with the declared eta / kappa labels beside it, the
/// per-step rankings, every candidate's model text, the winning model and its
/// fit.
///
/// @param config_path Path to a `.ferxsearch` file, or `""` for the inline form
/// @param model_path Base model (inline form only)
/// @param data_path Dataset, or `""` to use the model's `[data]` block
/// @param mfl MFL search space (`IOV` statements), quoted verbatim; `""`
///   searches every parameter carrying a free eta
/// @param column The occasion column; `""` takes the base model's
///   `iov_column`
/// @param distribution `"disjoint"`, `"joint"`, `"same-as-iiv"` or
///   `"explicit"`; `""` keeps the engine default
/// @param groups The kappa blocks for `distribution = "explicit"`, one
///   comma-separated parameter list per block
/// @param block_retries Extra starts per kappa beyond two in the largest
///   block; `< 0` keeps the engine default
/// @param rank `[rank] type`; `""` keeps the tool default (the BIC(random))
/// @param rank_cutoff `[rank] cutoff`; `NaN` keeps the default
/// @param threads Worker threads; `<= 0` lets the runner choose
/// @param retries Perturbed restarts per candidate; `< 0` keeps the default
/// @param resume Reuse the fits already journalled in `directory`
/// @param directory Where journals, `models.csv`, `models/<id>.ferx` and
///   `final.ferx` go; `""` keeps the run in memory
/// @param progress `0` silent, `1` the engine's step progress on stderr, `2`
///   that and a line per candidate on R's stdout (#677)
/// @return Named list: the model-table columns, the label columns, the
///   per-step ranking columns, the candidate model texts, `final_model`,
///   `final_fit`, the options as the engine read them, `notes` and `cancelled`
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_iovsearch(
    config_path: &str,
    model_path: &str,
    data_path: &str,
    mfl: &str,
    column: &str,
    distribution: &str,
    groups: Vec<String>,
    block_retries: i32,
    rank: &str,
    rank_cutoff: f64,
    threads: i32,
    retries: i32,
    resume: bool,
    directory: &str,
    progress: i32,
) -> Robj {
    entry(move || {
        let mut section = String::from("\n[iovsearch]\n");
        if !column.is_empty() {
            section.push_str(&format!("column = {}\n", toml_basic(column)));
        }
        if !distribution.is_empty() {
            section.push_str(&format!("distribution = {}\n", toml_basic(distribution)));
        }
        if !groups.is_empty() {
            // One comma-separated parameter list per block on the R side, a TOML
            // array of arrays here - the shape `[iovsearch] groups` is written in.
            let rendered: Vec<String> = groups
                .iter()
                .map(|g| {
                    let members: Vec<String> = g.split(',').map(|p| toml_basic(p.trim())).collect();
                    format!("[{}]", members.join(", "))
                })
                .collect();
            section.push_str(&format!("groups = [{}]\n", rendered.join(", ")));
        }
        if block_retries >= 0 {
            section.push_str(&format!("block_retries = {block_retries}\n"));
        }
        let text = search_config_text(
            model_path,
            data_path,
            mfl,
            rank,
            rank_cutoff,
            threads,
            retries,
            resume,
            &section,
        );
        let inline_dir = std::env::current_dir().unwrap_or_else(|_| std::path::PathBuf::from("."));
        let config =
            match search_config_for_tool(config_path, &text, &inline_dir, threads, retries, resume) {
                Ok(c) => c,
                Err(e) => return Err(format!("ferx_iovsearch: {e}")),
            };
        let options = match ferx_search::iovsearch::IovsearchOptions::from_config(&config) {
            Ok(o) => o,
            Err(e) => return Err(format!("ferx_iovsearch: {e}")),
        };
        let mut base = match config.load_base() {
            Ok(b) => b,
            Err(e) => return Err(format!("ferx_iovsearch: {e}")),
        };

        let cancel = CancelFlag::new();
        base.prepared.parsed.fit_options.cancel = Some(cancel.clone());

        let dir = (!directory.is_empty()).then(|| std::path::PathBuf::from(directory));
        let log = SearchLog::new(progress);
        let report = |event: ferx_search::iovsearch::IovsearchEvent| {
            use ferx_search::iovsearch::IovsearchEvent as E;
            if log.off() {
                return;
            }
            match event {
                E::InputStarted => slog!(log, "Fitting the input model..."),
                E::InputFinished { ofv, criterion } => {
                    slog!(log, "Input model: OFV {ofv:.3}, criterion {criterion:.3}")
                }
                E::FullIovStarted { parameters } => slog!(log, 
                    "Fitting the full-IOV model ({parameters} parameter{})...",
                    if parameters == 1 { "" } else { "s" }
                ),
                E::FullIovFinished { ofv, criterion } => {
                    slog!(log, "Full-IOV model: OFV {ofv:.3}, criterion {criterion:.3}")
                }
                E::StepStarted { step, candidates } => slog!(log, 
                    "Step {step}: fitting {candidates} candidate{}...",
                    if candidates == 1 { "" } else { "s" }
                ),
                E::StepFinished {
                    step,
                    best,
                    improved,
                } => slog!(log, 
                    "Step {step}: {} {} (criterion {:.3})",
                    if improved { "best" } else { "kept" },
                    best.0,
                    best.1
                ),
                E::CandidateFinished(c) => log.candidate(&c, None),
                // The event enum is #[non_exhaustive].
                _ => {}
            }
        };

        let result = match run_search_cancellable(&cancel, Some(&log), || {
            ferx_search::iovsearch::run_iovsearch(
                &config,
                &base,
                ferx_search::iovsearch::IovsearchRun {
                    dir: dir.clone(),
                    threads: config.run.threads,
                    cancel: Some(cancel.clone()),
                    progress: Some(&report),
                },
            )
        }) {
            Ok(r) => r,
            Err(e) => return Err(format!("ferx_iovsearch: {e}")),
        };

        let n = result.rows.len();
        let mut id = Vec::with_capacity(n);
        let mut parent = Vec::with_capacity(n);
        let mut step = Vec::with_capacity(n);
        let mut description = Vec::with_capacity(n);
        let mut etas = Vec::with_capacity(n);
        let mut kappas = Vec::with_capacity(n);
        let mut kappa_blocks = Vec::with_capacity(n);
        let mut n_parameters = Vec::with_capacity(n);
        let mut ofv = Vec::with_capacity(n);
        let mut criterion = Vec::with_capacity(n);
        let mut d_criterion = Vec::with_capacity(n);
        let mut rank_col = Vec::with_capacity(n);
        let mut converged = Vec::with_capacity(n);
        let mut passed = Vec::with_capacity(n);
        let mut failures = Vec::with_capacity(n);
        let mut error = Vec::with_capacity(n);
        let mut starts = Vec::with_capacity(n);
        let mut seconds = Vec::with_capacity(n);
        let mut selected = Vec::with_capacity(n);
        let mut step_kind = Vec::with_capacity(n);
        let mut eta_labels = Vec::with_capacity(n);
        let mut kappa_labels = Vec::with_capacity(n);
        let mut kappa_block_labels = Vec::with_capacity(n);
        let mut structure = Vec::with_capacity(n);
        for r in &result.rows {
            let (eta_map, kappa_map) = result
                .models
                .get(&r.id)
                .map(variability_labels)
                .unwrap_or_default();
            let eta_lab = resolved_labels(&r.structure.etas, &eta_map, omega_fallback);
            let kappa_lab = resolved_labels(&r.structure.kappas, &kappa_map, kappa_fallback);
            id.push(r.id.clone());
            parent.push(r.parent.clone().unwrap_or_default());
            step.push(r.step as i32);
            description.push(r.structure.description());
            etas.push(r.structure.etas.join(";"));
            kappas.push(r.structure.kappas.join(";"));
            kappa_blocks.push(
                r.structure
                    .kappa_blocks
                    .iter()
                    .map(|b| b.join(","))
                    .collect::<Vec<_>>()
                    .join(";"),
            );
            n_parameters.push(opt_f64(r.n_parameters.map(|v| v as f64)));
            ofv.push(opt_f64(r.ofv));
            criterion.push(r.criterion);
            d_criterion.push(opt_f64(r.d_criterion));
            rank_col.push(opt_f64(r.rank.map(|v| v as f64)));
            converged.push(opt_bool_chr(r.converged));
            passed.push(r.passed);
            failures.push(r.failures.join("; "));
            error.push(
                r.error
                    .as_ref()
                    .map(|e| e.message.clone())
                    .unwrap_or_default(),
            );
            starts.push(r.starts as i32);
            seconds.push(r.seconds);
            selected.push(r.selected);
            step_kind.push(
                result
                    .steps
                    .iter()
                    .find(|s| s.step == r.step)
                    .map(|s| s.kind.label().to_string())
                    .unwrap_or_default(),
            );
            eta_labels.push(eta_lab.join(";"));
            kappa_labels.push(kappa_lab.join(";"));
            kappa_block_labels.push(block_labels_of(
                &r.structure.kappas,
                &r.structure.kappa_blocks,
                &kappa_lab,
            ));
            structure.push(format!(
                "IIV({});IOV({})",
                labelled_iov_family(&r.structure.etas, &r.structure.eta_blocks, &eta_lab),
                labelled_iov_family(&r.structure.kappas, &r.structure.kappa_blocks, &kappa_lab)
            ));
        }

        let mut s_step = Vec::new();
        let mut s_kind = Vec::new();
        let mut s_parent = Vec::new();
        let mut s_id = Vec::new();
        let mut s_criterion = Vec::new();
        let mut s_d_criterion = Vec::new();
        let mut s_rank = Vec::new();
        let mut s_best = Vec::new();
        for summary in &result.steps {
            for r in &summary.ranked {
                s_step.push(summary.step as i32);
                s_kind.push(summary.kind.label().to_string());
                s_parent.push(summary.parent.clone());
                s_id.push(r.id.clone());
                s_criterion.push(r.criterion);
                s_d_criterion.push(opt_f64(r.d_criterion));
                s_rank.push(opt_f64(r.rank.map(|v| v as f64)));
                s_best.push(r.id == summary.best);
            }
        }

        let model_id: Vec<String> = result.models.keys().cloned().collect();
        let model_text: Vec<String> = result.models.values().map(|m| m.render()).collect();

        let final_model = result.final_model.render();
        let (final_eta_map, final_kappa_map) = variability_labels(&result.final_model);
        let (input_eta_map, input_kappa_map) = variability_labels(&result.input_model);
        let final_eta_lab = resolved_labels(
            &result.final_structure.etas,
            &final_eta_map,
            omega_fallback,
        );
        let final_kappa_lab = resolved_labels(
            &result.final_structure.kappas,
            &final_kappa_map,
            kappa_fallback,
        );
        let input_eta_lab = resolved_labels(
            &result.input_structure.etas,
            &input_eta_map,
            omega_fallback,
        );
        let input_kappa_lab = resolved_labels(
            &result.input_structure.kappas,
            &input_kappa_map,
            kappa_fallback,
        );
        let final_fit: Robj = match &result.final_fit {
            Some(fit) => match search_final_fit(fit, &final_model, &base.prepared.data_path) {
                Ok(l) => l.into(),
                Err(e) => return Err(format!("ferx_iovsearch: {e}")),
            },
            None => NULL.into(),
        };
        let input_row_ofv = result.row("input").and_then(|r| r.ofv).unwrap_or(f64::NAN);
        let input_criterion = result.row("input").map(|r| r.criterion).unwrap_or(f64::NAN);

        Ok(list!(
            id = id,
            parent = parent,
            step = step,
            description = description,
            etas = etas,
            kappas = kappas,
            kappa_blocks = kappa_blocks,
            n_parameters = n_parameters,
            ofv = ofv,
            criterion = criterion,
            d_criterion = d_criterion,
            rank = rank_col,
            converged = converged,
            passed = passed,
            failures = failures,
            error = error,
            starts = starts,
            seconds = seconds,
            selected = selected,
            step_kind = step_kind,
            eta_labels = eta_labels,
            kappa_labels = kappa_labels,
            kappa_block_labels = kappa_block_labels,
            structure = structure,
            s_step = s_step,
            s_kind = s_kind,
            s_parent = s_parent,
            s_id = s_id,
            s_criterion = s_criterion,
            s_d_criterion = s_d_criterion,
            s_rank = s_rank,
            s_best = s_best,
            model_id = model_id,
            model_text = model_text,
            input_model = result.input_model.render(),
            input_description = result.input_structure.description(),
            input_structure = format!(
                "IIV({});IOV({})",
                labelled_iov_family(
                    &result.input_structure.etas,
                    &result.input_structure.eta_blocks,
                    &input_eta_lab
                ),
                labelled_iov_family(
                    &result.input_structure.kappas,
                    &result.input_structure.kappa_blocks,
                    &input_kappa_lab
                )
            ),
            input_ofv = input_row_ofv,
            input_criterion = input_criterion,
            final_id = result.final_id.clone(),
            final_model = final_model,
            final_description = result.final_structure.description(),
            final_structure = format!(
                "IIV({});IOV({})",
                labelled_iov_family(
                    &result.final_structure.etas,
                    &result.final_structure.eta_blocks,
                    &final_eta_lab
                ),
                labelled_iov_family(
                    &result.final_structure.kappas,
                    &result.final_structure.kappa_blocks,
                    &final_kappa_lab
                )
            ),
            final_etas = final_eta_lab.clone(),
            final_kappas = final_kappa_lab.clone(),
            final_kappa_blocks = block_labels_of(
                &result.final_structure.kappas,
                &result.final_structure.kappa_blocks,
                &final_kappa_lab
            ),
            final_criterion = result.final_criterion,
            final_fit = final_fit,
            n_steps = result.steps.len() as i32,
            criterion_label = result.criterion.label().to_string(),
            distribution = options.distribution.label().to_string(),
            column = options
                .column
                .clone()
                .or_else(|| base.prepared.parsed.fit_options.iov_column.clone())
                .unwrap_or_default(),
            groups = options
                .groups
                .iter()
                .map(|g| g.join(","))
                .collect::<Vec<_>>(),
            block_retries = options.block_retries as i32,
            starts_base = options.starts as i32,
            opt_cutoff = opt_f64(options.cutoff),
            summary = ferx_search::iovsearch::render_summary(&result),
            directory = directory.to_string(),
            model = config.base.to_string_lossy().into_owned(),
            data = base.prepared.data_path.clone(),
            notes = result.notes.clone(),
            cancelled = result.cancelled,
        )
        .into())
    })
}

/// The columns of an AMD run's `steps.csv`, in order, from the engine.
///
/// @return Character vector of column names
/// @keywords internal
#[extendr]
fn ferx_rust_amd_step_columns() -> Vec<String> {
    entry(move || {
        Ok(ferx_search::amd::STEP_COLUMNS
            .iter()
            .map(|s| s.to_string())
            .collect())
    })
}

/// The columns of an AMD run's `candidates.csv`, in order, from the engine.
///
/// @return Character vector of column names
/// @keywords internal
#[extendr]
fn ferx_rust_amd_candidate_columns() -> Vec<String> {
    entry(move || {
        Ok(ferx_search::amd::CANDIDATE_COLUMNS
            .iter()
            .map(|s| s.to_string())
            .collect())
    })
}

/// The `[amd]` section an inline call renders.
fn amd_section(strategy: &str, retries_on: &str, skip: &[String]) -> String {
    let mut section = String::from("\n[amd]\n");
    if !strategy.is_empty() {
        section.push_str(&format!("strategy = {}\n", toml_basic(strategy)));
    }
    if !retries_on.is_empty() {
        section.push_str(&format!("retries = {}\n", toml_basic(retries_on)));
    }
    if !skip.is_empty() {
        let items: Vec<String> = skip.iter().map(|s| toml_basic(s)).collect();
        section.push_str(&format!("skip = [{}]\n", items.join(", ")));
    }
    section
}

/// The config, the options and the base model an AMD call runs on.
///
/// Both AMD entry points need the same three things, and the plan has to be
/// built from exactly what the run would use - a preview derived some other
/// way would be a second answer to the question the engine already answers.
#[allow(clippy::too_many_arguments)]
fn amd_config_and_base(
    config_path: &str,
    model_path: &str,
    data_path: &str,
    mfl: &str,
    strategy: &str,
    retries_on: &str,
    skip: &[String],
    rank: &str,
    rank_cutoff: f64,
    threads: i32,
    retries: i32,
    resume: bool,
) -> Result<
    (
        ferx_search::search::SearchConfig,
        ferx_search::amd::AmdOptions,
        ferx_search::search::BaseModel,
    ),
    String,
> {
    let section = amd_section(strategy, retries_on, skip);
    let text = search_config_text(
        model_path,
        data_path,
        mfl,
        rank,
        rank_cutoff,
        threads,
        retries,
        resume,
        &section,
    );
    let inline_dir = std::env::current_dir().unwrap_or_else(|_| std::path::PathBuf::from("."));
    let config =
        match search_config_for_tool(config_path, &text, &inline_dir, threads, retries, resume) {
            Ok(c) => c,
            Err(e) => return Err(format!("ferx_amd: {e}")),
        };
    // Before the dataset is read: a `skip` naming a step this strategy does
    // not run, or a space carrying a statement no step of the pipeline can
    // read, is refused by name rather than searched half-silently.
    let options = match ferx_search::amd::AmdOptions::from_config(&config) {
        Ok(o) => o,
        Err(e) => return Err(format!("ferx_amd: {e}")),
    };
    let base = match config.load_base() {
        Ok(b) => b,
        Err(e) => return Err(format!("ferx_amd: {e}")),
    };
    Ok((config, options, base))
}

/// The AMD pipeline as planned, without fitting anything.
///
/// The plan is what the engine computes before its first fit - which step runs
/// where, and why one will not - so this is the same list the run itself walks
/// rather than a second derivation of it.
///
/// @param config_path Path to a `.ferxsearch` file, or `""` for the inline form
/// @param model_path Base model (inline form only)
/// @param data_path Dataset, or `""` to use the model's `[data]` block
/// @param mfl MFL search space, quoted verbatim (inline form only)
/// @param strategy `"default"`, `"reevaluation"`, `"SIR"`, `"SRI"` or
///   `"RSI"`; `""` keeps the engine default
/// @param retries_on `"all_final"`, `"final"` or `"skip"`; `""` keeps the
///   engine default
/// @param skip Steps left out, by their `[amd] skip` spelling
/// @return Named list: `index`, `step`, `tool`, `rerun`, `directory`,
///   `skipped`, and the options as the engine read them
/// @keywords internal
#[extendr]
fn ferx_rust_amd_plan(
    config_path: &str,
    model_path: &str,
    data_path: &str,
    mfl: &str,
    strategy: &str,
    retries_on: &str,
    skip: Vec<String>,
) -> Robj {
    entry(move || {
        let (config, options, base) = amd_config_and_base(
            config_path,
            model_path,
            data_path,
            mfl,
            strategy,
            retries_on,
            &skip,
            "",
            f64::NAN,
            0,
            -1,
            false,
        )?;
        let ctx = ferx_search::amd::Context::from_base(&base);
        let plan = match ferx_search::amd::plan(&options, &config.mfl, &ctx) {
            Ok(p) => p,
            Err(e) => return Err(format!("ferx_amd: {e}")),
        };
        Ok(list!(
            index = plan.iter().map(|s| s.index as i32).collect::<Vec<_>>(),
            step = plan
                .iter()
                .map(|s| s.step.label().to_string())
                .collect::<Vec<_>>(),
            tool = plan
                .iter()
                .map(|s| s.step.tool().to_string())
                .collect::<Vec<_>>(),
            rerun = plan.iter().map(|s| s.rerun).collect::<Vec<_>>(),
            directory = plan.iter().map(|s| s.dir.clone()).collect::<Vec<_>>(),
            skipped = plan
                .iter()
                .map(|s| s.skipped.clone().unwrap_or_default())
                .collect::<Vec<_>>(),
            strategy = options.strategy.label().to_string(),
            retries_on = options.retries.label().to_string(),
            skip_steps = options
                .skip
                .iter()
                .map(|s| s.label().to_string())
                .collect::<Vec<_>>(),
            iov_column = ctx.iov_column.clone().unwrap_or_default(),
            model = config.base.to_string_lossy().into_owned(),
            data = base.prepared.data_path.clone(),
        )
        .into())
    })
}

/// The AMD pipeline - Pharmpy's `amd`, run end to end.
///
/// Takes either a `.ferxsearch` file (`config_path`) or the inline arguments,
/// which are rendered into one. Returns the step table and the candidate table
/// in the engine's own column orders, the final model text and its fit.
///
/// `directory` is required, unlike the single-tool bindings: AMD materialises
/// every step's input model as a file, both because that is what the next tool
/// reads and because the report - `steps.csv`, `candidates.csv`, one directory
/// per step - is the product.
///
/// @param config_path Path to a `.ferxsearch` file, or `""` for the inline form
/// @param model_path Base model (inline form only)
/// @param data_path Dataset, or `""` to use the model's `[data]` block
/// @param mfl MFL search space, quoted verbatim (inline form only)
/// @param strategy `"default"`, `"reevaluation"`, `"SIR"`, `"SRI"` or
///   `"RSI"`; `""` keeps the engine default
/// @param retries_on Which selected models get the perturbed-restart pass:
///   `"all_final"`, `"final"` or `"skip"`; `""` keeps the engine default
/// @param skip Steps left out, by their `[amd] skip` spelling
/// @param rank `[rank] type`; `""` keeps each tool's default
/// @param rank_cutoff `[rank] cutoff`; `NaN` keeps the default
/// @param threads Worker threads; `<= 0` lets the runner choose
/// @param retries Perturbed restarts per candidate; `< 0` keeps the default
/// @param resume Reuse the fits already journalled in `directory`
/// @param directory Where every step's directory, `steps.csv`,
///   `candidates.csv` and `final.ferx` go
/// @param progress `0` silent, `1` the engine's step progress on stderr, `2`
///   that and a line per candidate on R's stdout (#677)
/// @return Named list: the step-table columns, the candidate-table columns,
///   `input_model`, `final_model`, `final_fit`, the options as the engine read
///   them, `notes` and `cancelled`
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_amd(
    config_path: &str,
    model_path: &str,
    data_path: &str,
    mfl: &str,
    strategy: &str,
    retries_on: &str,
    skip: Vec<String>,
    rank: &str,
    rank_cutoff: f64,
    threads: i32,
    retries: i32,
    resume: bool,
    directory: &str,
    progress: i32,
) -> Robj {
    entry(move || {
        if directory.is_empty() {
            return Err("ferx_amd: a run directory is required".to_string());
        }
        let (config, options, mut base) = amd_config_and_base(
            config_path,
            model_path,
            data_path,
            mfl,
            strategy,
            retries_on,
            &skip,
            rank,
            rank_cutoff,
            threads,
            retries,
            resume,
        )?;

        // One flag, two paths into the engine: `AmdRun::cancel` stops the pipeline
        // between steps, and the copy on `fit_options` unwinds the fits already in
        // flight (the same wiring every search tool here uses).
        let cancel = CancelFlag::new();
        base.prepared.parsed.fit_options.cancel = Some(cancel.clone());

        let log = SearchLog::new(progress);
        let report = |event: ferx_search::amd::AmdEvent| {
            use ferx_search::amd::AmdEvent as E;
            if log.off() {
                return;
            }
            let show = |v: Option<f64>| {
                v.map(|v| format!("{v:.3}"))
                    .unwrap_or_else(|| "-".to_string())
            };
            match event {
                E::Planned { steps } => {
                    for s in &steps {
                        match &s.skipped {
                            Some(reason) => {
                                slog!(log, "  {} {:<12} skipped: {reason}", s.index, s.step.label())
                            }
                            None => slog!(log, "  {} {:<12} -> {}", s.index, s.step.label(), s.dir),
                        }
                    }
                }
                E::StartStarted => slog!(log, "Fitting the starting model..."),
                E::StartFinished { ofv } => slog!(log, "Starting model: OFV {}", show(ofv)),
                E::StepStarted {
                    position,
                    total,
                    step,
                    rerun,
                    ..
                } => slog!(log, 
                    "Step {position}/{total}: {}{} ({})...",
                    step.label(),
                    if rerun { " (rerun)" } else { "" },
                    step.tool()
                ),
                E::StepSkipped { step, reason, .. } => {
                    slog!(log, "Skipping {}: {reason}", step.label())
                }
                E::StepFailed { step, error, .. } => slog!(log, 
                    "Step {} failed: {error}; carrying on from the model it was handed",
                    step.label()
                ),
                E::StepFinished {
                    step,
                    criterion,
                    before,
                    after,
                    selected,
                    ..
                } => slog!(log, 
                    "  {} done: {criterion} {} -> {}; selected {}",
                    step.label(),
                    show(before),
                    show(after),
                    if selected.is_empty() {
                        "nothing".to_string()
                    } else {
                        selected.join("; ")
                    }
                ),
                E::RetriesStarted { starts, .. } => {
                    slog!(log, "  retries: refitting the selected model with {starts} starts...")
                }
                E::RetriesFinished { improved, ofv } => slog!(log, 
                    "  retries: {} (OFV {})",
                    if improved { "improved" } else { "kept" },
                    show(ofv)
                ),
                E::CandidateFinished {
                    tool, candidate, ..
                } => log.candidate(&candidate, Some(tool)),
                // The event enum is #[non_exhaustive].
                _ => {}
            }
        };

        let dir = std::path::PathBuf::from(directory);
        let result = match run_search_cancellable(&cancel, Some(&log), || {
            ferx_search::amd::run_amd(
                &config,
                &base,
                ferx_search::amd::AmdRun {
                    dir: dir.clone(),
                    threads: config.run.threads,
                    cancel: Some(cancel.clone()),
                    progress: Some(&report),
                },
            )
        }) {
            Ok(r) => r,
            Err(e) => return Err(format!("ferx_amd: {e}")),
        };

        // The step table, column for column as `STEP_COLUMNS` orders it, with the
        // pipeline position beside the step's name: a `reevaluation` run carries
        // two rows called `iivsearch`, and the name alone would not say which.
        let n = result.steps.len();
        let mut s_index = Vec::with_capacity(n);
        let mut s_step = Vec::with_capacity(n);
        let mut s_tool = Vec::with_capacity(n);
        let mut s_rerun = Vec::with_capacity(n);
        let mut s_dir = Vec::with_capacity(n);
        let mut s_status = Vec::with_capacity(n);
        let mut s_reason = Vec::with_capacity(n);
        let mut s_criterion = Vec::with_capacity(n);
        let mut s_value_before = Vec::with_capacity(n);
        let mut s_value_after = Vec::with_capacity(n);
        let mut s_ofv_before = Vec::with_capacity(n);
        let mut s_ofv_after = Vec::with_capacity(n);
        let mut s_candidates = Vec::with_capacity(n);
        let mut s_selected = Vec::with_capacity(n);
        let mut s_seconds = Vec::with_capacity(n);
        let mut s_notes = Vec::with_capacity(n);
        for s in &result.steps {
            s_index.push(s.index as i32);
            s_step.push(s.step.label().to_string());
            s_tool.push(s.step.tool().to_string());
            s_rerun.push(s.rerun);
            s_dir.push(s.dir.clone());
            s_status.push(s.status().to_string());
            s_reason.push(s.reason().unwrap_or_default().to_string());
            s_criterion.push(s.criterion.to_string());
            s_value_before.push(opt_f64(s.value_before));
            s_value_after.push(opt_f64(s.value_after));
            s_ofv_before.push(opt_f64(s.ofv_before));
            s_ofv_after.push(opt_f64(s.ofv_after));
            s_candidates.push(s.candidates as i32);
            s_selected.push(s.selected.join("; "));
            s_seconds.push(s.seconds);
            s_notes.push(s.notes.join("; "));
        }

        // Every candidate of every step, as `CANDIDATE_COLUMNS` orders it. The
        // strictness verdict and its reasons travel with each row: a step's winner
        // is only as trustworthy as the gate's verdict on the siblings it beat.
        let m = result.rows.len();
        let mut c_step = Vec::with_capacity(m);
        let mut c_tool = Vec::with_capacity(m);
        let mut c_id = Vec::with_capacity(m);
        let mut c_parent = Vec::with_capacity(m);
        let mut c_description = Vec::with_capacity(m);
        let mut c_criterion = Vec::with_capacity(m);
        let mut c_value = Vec::with_capacity(m);
        let mut c_d_value = Vec::with_capacity(m);
        let mut c_ofv = Vec::with_capacity(m);
        let mut c_d_ofv = Vec::with_capacity(m);
        let mut c_rank = Vec::with_capacity(m);
        let mut c_converged = Vec::with_capacity(m);
        let mut c_passed = Vec::with_capacity(m);
        let mut c_failures = Vec::with_capacity(m);
        let mut c_error = Vec::with_capacity(m);
        let mut c_note = Vec::with_capacity(m);
        let mut c_seconds = Vec::with_capacity(m);
        let mut c_selected = Vec::with_capacity(m);
        for r in &result.rows {
            c_step.push(r.step as i32);
            c_tool.push(r.tool.clone());
            c_id.push(r.id.clone());
            c_parent.push(r.parent.clone().unwrap_or_default());
            c_description.push(r.description.clone());
            c_criterion.push(r.criterion.to_string());
            c_value.push(opt_f64(r.value));
            c_d_value.push(opt_f64(r.d_value));
            c_ofv.push(opt_f64(r.ofv));
            c_d_ofv.push(opt_f64(r.d_ofv));
            c_rank.push(opt_f64(r.rank.map(|v| v as f64)));
            c_converged.push(opt_bool_chr(r.converged));
            c_passed.push(r.passed);
            c_failures.push(r.failures.join("; "));
            c_error.push(r.error.clone().unwrap_or_default());
            c_note.push(r.note.clone().unwrap_or_default());
            c_seconds.push(r.seconds);
            c_selected.push(r.selected);
        }

        let final_model = result.final_model.render();
        let final_fit: Robj = match &result.final_fit {
            Some(fit) => match search_final_fit(fit, &final_model, &base.prepared.data_path) {
                Ok(l) => l.into(),
                Err(e) => return Err(format!("ferx_amd: {e}")),
            },
            None => NULL.into(),
        };

        Ok(list!(
            s_index = s_index,
            s_step = s_step,
            s_tool = s_tool,
            s_rerun = s_rerun,
            s_dir = s_dir,
            s_status = s_status,
            s_reason = s_reason,
            s_criterion = s_criterion,
            s_value_before = s_value_before,
            s_value_after = s_value_after,
            s_ofv_before = s_ofv_before,
            s_ofv_after = s_ofv_after,
            s_candidates = s_candidates,
            s_selected = s_selected,
            s_seconds = s_seconds,
            s_notes = s_notes,
            c_step = c_step,
            c_tool = c_tool,
            c_id = c_id,
            c_parent = c_parent,
            c_description = c_description,
            c_criterion = c_criterion,
            c_value = c_value,
            c_d_value = c_d_value,
            c_ofv = c_ofv,
            c_d_ofv = c_d_ofv,
            c_rank = c_rank,
            c_converged = c_converged,
            c_passed = c_passed,
            c_failures = c_failures,
            c_error = c_error,
            c_note = c_note,
            c_seconds = c_seconds,
            c_selected = c_selected,
            input_model = result.input_model.render(),
            input_ofv = opt_f64(result.input_fit.as_ref().map(|f| f.ofv)),
            final_model = final_model,
            final_ofv = opt_f64(result.final_fit.as_ref().map(|f| f.ofv)),
            final_fit = final_fit,
            d_ofv = opt_f64(result.d_ofv()),
            strategy = options.strategy.label().to_string(),
            retries_on = options.retries.label().to_string(),
            skip_steps = options
                .skip
                .iter()
                .map(|s| s.label().to_string())
                .collect::<Vec<_>>(),
            summary = ferx_search::amd::render_summary(&result),
            directory = directory.to_string(),
            steps_csv = ferx_search::amd::steps_path(&dir)
                .to_string_lossy()
                .into_owned(),
            candidates_csv = ferx_search::amd::candidates_path(&dir)
                .to_string_lossy()
                .into_owned(),
            final_model_path = ferx_search::amd::final_model_path(&dir)
                .to_string_lossy()
                .into_owned(),
            // The base model as the config resolved it, so the R object names the
            // same file in both entry forms.
            model = config.base.to_string_lossy().into_owned(),
            data = base.prepared.data_path.clone(),
            notes = result.notes.clone(),
            cancelled = result.cancelled,
        )
        .into())
    })
}

// ---------------------------------------------------------------------------
//  Global model search (ferx-r #364)
// ---------------------------------------------------------------------------
//
// The sixth search tool, over `ferx_search::globalsearch` (ferx-core #1185).
// Where the stepwise tools walk one axis of the model space at a time, this
// one lays the structural categories and the optional covariate pairs out as
// a grid and searches it globally - every point (`exhaustive`) or a genetic
// algorithm over it (`ga`). The two rules the rest of the family follows hold
// here too: the inline form renders a `.ferxsearch` file for the engine's own
// loader rather than translating arguments into MFL, and every column of the
// model table is the engine's, in `globalsearch::MODEL_COLUMNS` order.

/// The `[globalsearch.ga]` knobs of one `GaOptions`, as parallel name /
/// value / kind vectors.
///
/// The same shape as [`search_penalty_columns`], and for the same reason: R
/// needs the key list to check a `ga = list(...)` argument against, and the
/// value list to report what the search actually used. `kind` says how R must
/// format the value for TOML - a count, a probability or a flag - so the
/// argument's type rules live here beside the field they belong to rather
/// than in a second table on the R side.
fn globalsearch_ga_columns(
    g: &ferx_search::globalsearch::GaOptions,
) -> (Vec<String>, Vec<f64>, Vec<String>) {
    let rows: [(&str, f64, &str); 14] = [
        ("population_size", g.population_size as f64, "count"),
        ("generations", g.generations as f64, "count"),
        ("crossover_rate", g.crossover_rate, "number"),
        ("mutation_rate", g.mutation_rate, "number"),
        (
            "gene_mutation_probability",
            g.gene_mutation_probability,
            "number",
        ),
        ("elites", g.elites as f64, "count"),
        ("tournament_size", g.tournament_size as f64, "count"),
        ("downhill_period", g.downhill_period as f64, "count"),
        ("niches", g.niches as f64, "count"),
        ("niche_radius", g.niche_radius as f64, "count"),
        ("niche_penalty", g.niche_penalty, "number"),
        ("sharing_alpha", g.sharing_alpha, "number"),
        (
            "final_downhill",
            if g.final_downhill { 1.0 } else { 0.0 },
            "flag",
        ),
        ("seed", g.seed as f64, "count"),
    ];
    let mut name = Vec::with_capacity(rows.len());
    let mut value = Vec::with_capacity(rows.len());
    let mut kind = Vec::with_capacity(rows.len());
    for (k, v, t) in rows {
        name.push(k.to_string());
        value.push(v);
        kind.push(t.to_string());
    }
    (name, value, kind)
}

/// The `[globalsearch.ga]` and `[rank.penalties]` keys, with the engine's own
/// defaults.
///
/// What the R argument checker validates a `ga = list(...)` /
/// `penalties = list(...)` against, so an unknown knob is refused by name on
/// the R side - before a config file is rendered - rather than surfacing as a
/// TOML `unknown field` from the loader.
///
/// @return Named list: `ga_name`, `ga_value`, `ga_kind`, `penalty_name`,
///   `penalty_value`
/// @keywords internal
#[extendr]
fn ferx_rust_globalsearch_option_keys() -> Robj {
    entry(move || {
        let (ga_name, ga_value, ga_kind) =
            globalsearch_ga_columns(&ferx_search::globalsearch::GaOptions::default());
        let (penalty_name, penalty_value, _) =
            search_penalty_columns(&ferx_search::search::Penalties::default());
        Ok(list!(
            ga_name = ga_name,
            ga_value = ga_value,
            ga_kind = ga_kind,
            penalty_name = penalty_name,
            penalty_value = penalty_value,
        )
        .into())
    })
}

/// The columns of a global search's `models.csv`, in order, from the engine.
///
/// @return Character vector of column names
/// @keywords internal
#[extendr]
fn ferx_rust_globalsearch_columns() -> Vec<String> {
    entry(move || {
        Ok(ferx_search::globalsearch::MODEL_COLUMNS
            .iter()
            .map(|s| s.to_string())
            .collect())
    })
}

/// The `[globalsearch]`, `[globalsearch.ga]` and `[rank.penalties]` sections
/// an inline call renders.
///
/// The GA knobs and the penalty charges arrive as parallel key / value
/// vectors and are emitted verbatim: R has already checked each name against
/// the engine's own key list and formatted each value for its type, and the
/// engine's `deny_unknown_fields` is the backstop. Both sub-tables are written
/// after `[globalsearch]` so the TOML reads in the order the engine parses it.
fn globalsearch_section(
    algorithm: &str,
    iiv_strategy: &str,
    max_models: i32,
    ga_keys: &[String],
    ga_values: &[String],
    penalty_keys: &[String],
    penalty_values: &[String],
) -> String {
    let mut section = String::from("\n[globalsearch]\n");
    if !algorithm.is_empty() {
        section.push_str(&format!("algorithm = {}\n", toml_basic(algorithm)));
    }
    if !iiv_strategy.is_empty() {
        section.push_str(&format!("iiv_strategy = {}\n", toml_basic(iiv_strategy)));
    }
    if max_models > 0 {
        section.push_str(&format!("max_models = {max_models}\n"));
    }
    if !ga_keys.is_empty() {
        section.push_str("\n[globalsearch.ga]\n");
        for (k, v) in ga_keys.iter().zip(ga_values.iter()) {
            section.push_str(&format!("{k} = {v}\n"));
        }
    }
    if !penalty_keys.is_empty() {
        section.push_str("\n[rank.penalties]\n");
        for (k, v) in penalty_keys.iter().zip(penalty_values.iter()) {
            section.push_str(&format!("{k} = {v}\n"));
        }
    }
    section
}

/// Global model search - pyDarwin's genetic algorithm, or exhaustive
/// enumeration, over one candidate grid.
///
/// Takes either a `.ferxsearch` file (`config_path`) or the inline arguments,
/// which are rendered into one. Returns the model table in the engine's own
/// `MODEL_COLUMNS` order - with the three search-level charges beside the
/// fitness they went into - the GA's per-generation trajectory, every
/// candidate's model text, the winning model and its fit.
///
/// @param config_path Path to a `.ferxsearch` file, or `""` for the inline form
/// @param model_path Base model (inline form only)
/// @param data_path Dataset, or `""` to use the model's `[data]` block
/// @param mfl MFL search space, quoted verbatim (inline form only)
/// @param algorithm `"ga"` or `"exhaustive"`; `""` keeps the engine default
/// @param iiv_strategy `"absorption_delay"`, `"add_diagonal"` or `"no_add"`;
///   `""` keeps the engine default
/// @param max_models Cap on an exhaustive enumeration; `<= 0` keeps the default
/// @param ga_keys `[globalsearch.ga]` keys, checked against the engine's own
///   list on the R side
/// @param ga_values The values for `ga_keys`, formatted as TOML by R
/// @param penalty_keys `[rank.penalties]` charges to override
/// @param penalty_values The values for `penalty_keys`, formatted as TOML by R
/// @param rank `[rank] type`; `""` keeps the tool default (penalized fitness)
/// @param rank_cutoff `[rank] cutoff`; `NaN` keeps the default
/// @param threads Worker threads; `<= 0` lets the runner choose
/// @param retries Perturbed restarts per candidate; `< 0` keeps the default
/// @param resume Reuse the fits already journalled in `directory`
/// @param directory Where journals, `models.csv`, `generations.csv`,
///   `models/<id>.ferx` and `final.ferx` go; `""` keeps the run in memory
/// @param progress `0` silent, `1` the engine's batch progress on stderr, `2`
///   that and a line per candidate on R's stdout (#677)
/// @return Named list: the model-table columns, the per-row charges, the axes,
///   the GA generations, the candidate model texts, `final_model`,
///   `final_fit`, the options as the engine read them, `notes` and `cancelled`
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn ferx_rust_globalsearch(
    config_path: &str,
    model_path: &str,
    data_path: &str,
    mfl: &str,
    algorithm: &str,
    iiv_strategy: &str,
    max_models: i32,
    ga_keys: Vec<String>,
    ga_values: Vec<String>,
    penalty_keys: Vec<String>,
    penalty_values: Vec<String>,
    rank: &str,
    rank_cutoff: f64,
    threads: i32,
    retries: i32,
    resume: bool,
    directory: &str,
    progress: i32,
) -> Robj {
    entry(move || {
        let section = globalsearch_section(
            algorithm,
            iiv_strategy,
            max_models,
            &ga_keys,
            &ga_values,
            &penalty_keys,
            &penalty_values,
        );
        let text = search_config_text(
            model_path,
            data_path,
            mfl,
            rank,
            rank_cutoff,
            threads,
            retries,
            resume,
            &section,
        );
        let inline_dir = std::env::current_dir().unwrap_or_else(|_| std::path::PathBuf::from("."));
        let config =
            match search_config_for_tool(config_path, &text, &inline_dir, threads, retries, resume) {
                Ok(c) => c,
                Err(e) => return Err(format!("ferx_globalsearch: {e}")),
            };
        // Both refusals happen before the dataset is read: a file whose keys this
        // tool cannot honour, and a space it cannot lay out as a grid - an
        // ALLOMETRY or variability statement is another tool's axis and is named
        // rather than quietly dropped from the grid.
        let options = match ferx_search::globalsearch::GlobalsearchOptions::from_config(&config) {
            Ok(o) => o,
            Err(e) => return Err(format!("ferx_globalsearch: {e}")),
        };
        if let Err(e) = ferx_search::globalsearch::GlobalsearchOptions::check_space(&config) {
            return Err(format!("ferx_globalsearch: {e}"));
        }
        let mut base = match config.load_base() {
            Ok(b) => b,
            Err(e) => return Err(format!("ferx_globalsearch: {e}")),
        };

        // One flag, two paths into the engine: `GlobalsearchRun::cancel` stops the
        // batch loop, and the copy on `fit_options` unwinds the fits already in
        // flight (the same wiring every search tool here uses).
        let cancel = CancelFlag::new();
        base.prepared.parsed.fit_options.cancel = Some(cancel.clone());

        let dir = (!directory.is_empty()).then(|| std::path::PathBuf::from(directory));
        let log = SearchLog::new(progress);
        let report = |event: ferx_search::globalsearch::GlobalsearchEvent| {
            use ferx_search::globalsearch::GlobalsearchEvent as E;
            if log.off() {
                return;
            }
            match event {
                E::InputStarted => slog!(log, "Fitting the input model..."),
                E::InputFinished { ofv, criterion } => {
                    slog!(log, "Input model: OFV {ofv:.3}, criterion {criterion:.3}")
                }
                E::Space { axes, size } => slog!(log, 
                    "Grid: {size} point{} over {axes} ax{}",
                    if size == 1 { "" } else { "s" },
                    if axes == 1 { "is" } else { "es" }
                ),
                E::BatchStarted {
                    step,
                    proposed,
                    candidates,
                } => slog!(log, 
                    "{step}: {proposed} genome{} proposed, {candidates} to fit...",
                    if proposed == 1 { "" } else { "s" }
                ),
                E::BatchFinished { step, best } => match best {
                    Some((id, fitness)) => slog!(log, "{step}: best {id} (fitness {fitness:.3})"),
                    None => slog!(log, "{step}: no candidate passed the gate"),
                },
                E::CandidateFinished(c) => log.candidate(&c, None),
                // The event enum is #[non_exhaustive].
                _ => {}
            }
        };

        let result = match run_search_cancellable(&cancel, Some(&log), || {
            ferx_search::globalsearch::run_globalsearch(
                &config,
                &base,
                ferx_search::globalsearch::GlobalsearchRun {
                    dir: dir.clone(),
                    threads: config.run.threads,
                    cancel: Some(cancel.clone()),
                    progress: Some(&report),
                    ..Default::default()
                },
            )
        }) {
            Ok(r) => r,
            Err(e) => return Err(format!("ferx_globalsearch: {e}")),
        };

        // The model table, column for column as `MODEL_COLUMNS` orders it, then
        // the three charges that separate a row's fitness from its criterion.
        // Those are not a fourth table: `fitness_of` in the engine is what they
        // restate, so that a genome which lost to a tie-break penalty does not
        // read as though it lost on OFV (#364).
        let penalties = result.options.penalties;
        let n = result.rows.len();
        let mut id = Vec::with_capacity(n);
        let mut parent = Vec::with_capacity(n);
        let mut step = Vec::with_capacity(n);
        let mut genome = Vec::with_capacity(n);
        let mut absorption = Vec::with_capacity(n);
        let mut elimination = Vec::with_capacity(n);
        let mut peripherals = Vec::with_capacity(n);
        let mut transits = Vec::with_capacity(n);
        let mut lagtime = Vec::with_capacity(n);
        let mut covariates = Vec::with_capacity(n);
        let mut n_parameters = Vec::with_capacity(n);
        let mut ofv = Vec::with_capacity(n);
        let mut criterion = Vec::with_capacity(n);
        let mut fitness = Vec::with_capacity(n);
        let mut rank_col = Vec::with_capacity(n);
        let mut converged = Vec::with_capacity(n);
        let mut passed = Vec::with_capacity(n);
        let mut failures = Vec::with_capacity(n);
        let mut error = Vec::with_capacity(n);
        let mut seconds = Vec::with_capacity(n);
        let mut selected = Vec::with_capacity(n);
        let mut non_influential = Vec::with_capacity(n);
        let mut duplicate_of = Vec::with_capacity(n);
        let mut reused = Vec::with_capacity(n);
        let mut charge_non_influential = Vec::with_capacity(n);
        let mut charge_gate = Vec::with_capacity(n);
        let mut charge_crash = Vec::with_capacity(n);
        for r in &result.rows {
            let s = r.structure;
            id.push(r.id.clone());
            parent.push(r.parent.clone().unwrap_or_default());
            step.push(r.step.clone());
            // Empty for the input row, which is no point of the grid.
            genome.push(
                r.genome
                    .as_ref()
                    .map(|_| r.description.clone())
                    .unwrap_or_default(),
            );
            absorption.push(
                s.map(|s| s.absorption.label().to_string())
                    .unwrap_or_default(),
            );
            elimination.push(
                s.map(|s| s.elimination.label().to_string())
                    .unwrap_or_default(),
            );
            peripherals.push(s.map(|s| s.peripherals.to_string()).unwrap_or_default());
            // `0` when the drug is absorbed first-order, `N` for the estimated
            // count - the same three spellings `models.csv` writes.
            transits.push(
                s.map(|s| match s.transits {
                    None => "0".to_string(),
                    Some(t) => t.to_string(),
                })
                .unwrap_or_default(),
            );
            lagtime.push(
                s.map(|s| if s.lagtime { "ON" } else { "OFF" }.to_string())
                    .unwrap_or_default(),
            );
            covariates.push(
                r.effects
                    .iter()
                    .map(|e| format!("{}={}", e.pair_key(), e.form_label()))
                    .collect::<Vec<_>>()
                    .join(";"),
            );
            n_parameters.push(opt_f64(r.n_parameters.map(|v| v as f64)));
            ofv.push(opt_f64(r.ofv));
            criterion.push(r.criterion);
            fitness.push(r.fitness);
            rank_col.push(opt_f64(r.rank.map(|v| v as f64)));
            converged.push(opt_bool_chr(r.converged));
            passed.push(r.passed);
            failures.push(r.failures.join("; "));
            error.push(
                r.error
                    .as_ref()
                    .map(|e| e.message.clone())
                    .unwrap_or_default(),
            );
            seconds.push(r.seconds);
            selected.push(r.selected);
            non_influential.push(r.non_influential as i32);
            duplicate_of.push(r.duplicate_of.clone().unwrap_or_default());
            reused.push(r.reused);
            // The decomposition the engine applies: a row with no usable
            // criterion is charged the crash value outright, anything else is its
            // criterion plus the non-influential tie-break and, when the gate
            // refused it, the gate charge. The three always sum to
            // `fitness - criterion`, or to `fitness` when there is no criterion.
            let (c_ni, c_gate, c_crash) = if r.error.is_some() || !r.criterion.is_finite() {
                (0.0, 0.0, penalties.crash)
            } else {
                (
                    penalties.non_influential_charge(r.non_influential),
                    if r.passed { 0.0 } else { penalties.gate },
                    0.0,
                )
            };
            charge_non_influential.push(c_ni);
            charge_gate.push(c_gate);
            charge_crash.push(c_crash);
        }

        // The grid, axis by axis, as a named list of allele labels - the engine's
        // own labels, so the `genome` column and the axes read in one vocabulary.
        let axis_names: Vec<String> = result.axes.iter().map(|(n, _)| n.clone()).collect();
        let axis_values: Vec<Robj> = result
            .axes
            .iter()
            .map(|(_, alleles)| alleles.clone().into())
            .collect();
        let mut axes = List::from_values(axis_values);
        let _ = axes.set_names(&axis_names);

        // The GA's trajectory; empty for an exhaustive search.
        let mut g_index = Vec::with_capacity(result.generations.len());
        let mut g_best = Vec::with_capacity(result.generations.len());
        let mut g_best_fitness = Vec::with_capacity(result.generations.len());
        let mut g_mean_fitness = Vec::with_capacity(result.generations.len());
        let mut g_polished = Vec::with_capacity(result.generations.len());
        for g in &result.generations {
            g_index.push(g.index as i32);
            g_best.push(
                result
                    .rows
                    .iter()
                    .find(|r| r.genome.as_ref() == Some(&g.best))
                    .map(|r| r.id.clone())
                    .unwrap_or_default(),
            );
            g_best_fitness.push(g.best_fitness);
            g_mean_fitness.push(g.mean_fitness);
            g_polished.push(g.polished as i32);
        }

        // Every candidate's text, so a user can read or refit the model the table
        // ranked second without re-running the search.
        let model_id: Vec<String> = result.models.keys().cloned().collect();
        let model_text: Vec<String> = result.models.values().map(|m| m.render()).collect();

        let final_model = result.final_model.render();
        let final_fit: Robj = match &result.final_fit {
            Some(fit) => match search_final_fit(fit, &final_model, &base.prepared.data_path) {
                Ok(l) => l.into(),
                Err(e) => return Err(format!("ferx_globalsearch: {e}")),
            },
            None => NULL.into(),
        };

        let (ga_name, ga_value, _) = globalsearch_ga_columns(&result.options.ga);
        let (penalty_name, penalty_value, _) = search_penalty_columns(&penalties);
        let input_row = result.row("input");

        Ok(list!(
            id = id,
            parent = parent,
            step = step,
            genome = genome,
            absorption = absorption,
            elimination = elimination,
            peripherals = peripherals,
            transits = transits,
            lagtime = lagtime,
            covariates = covariates,
            n_parameters = n_parameters,
            ofv = ofv,
            criterion = criterion,
            fitness = fitness,
            rank = rank_col,
            converged = converged,
            passed = passed,
            failures = failures,
            error = error,
            seconds = seconds,
            selected = selected,
            non_influential = non_influential,
            duplicate_of = duplicate_of,
            reused = reused,
            charge_non_influential = charge_non_influential,
            charge_gate = charge_gate,
            charge_crash = charge_crash,
            axes = axes,
            space_size = result.space_size as f64,
            g_index = g_index,
            g_best = g_best,
            g_best_fitness = g_best_fitness,
            g_mean_fitness = g_mean_fitness,
            g_polished = g_polished,
            model_id = model_id,
            model_text = model_text,
            input_model = result.input_model.render(),
            input_ofv = opt_f64(input_row.and_then(|r| r.ofv)),
            input_criterion = input_row.map(|r| r.criterion).unwrap_or(f64::NAN),
            input_fitness = input_row.map(|r| r.fitness).unwrap_or(f64::NAN),
            final_id = result.final_id.clone(),
            final_model = final_model,
            final_fitness = result.final_fitness,
            final_fit = final_fit,
            n_fitted = result.n_fitted() as i32,
            criterion_label = result.criterion.label().to_string(),
            algorithm = result.options.algorithm.label().to_string(),
            iiv_strategy = result.options.iiv_strategy.label().to_string(),
            max_models = result.options.max_models as f64,
            rank_cutoff = options.cutoff.unwrap_or(f64::NAN),
            // The effective schedule, not the file's keys: what the search
            // charged, which is the only thing the fitness column can be read
            // against. Both schedules come from the same helpers the key list
            // and `ferx_search_config()` use, so a charge cannot be named one
            // way here and another there.
            penalty_name = penalty_name,
            penalty_value = penalty_value,
            ga_name = ga_name,
            ga_value = ga_value,
            summary = ferx_search::globalsearch::render_summary(&result),
            directory = directory.to_string(),
            // The base model as the config resolved it, so the R object names the
            // same file in both entry forms.
            model = config.base.to_string_lossy().into_owned(),
            data = base.prepared.data_path.clone(),
            notes = result.notes.clone(),
            cancelled = result.cancelled,
        )
        .into())
    })
}

extendr_module! {
    mod ferx;
    fn ferx_rust_fit;
    fn ferx_rust_simulate;
    fn ferx_rust_simulate_from_fit;
    fn ferx_rust_simulate_adaptive;
    fn ferx_rust_simulate_adaptive_from_fit;
    fn ferx_rust_simulate_with_uncertainty;
    fn ferx_rust_predict;
    fn ferx_rust_predict_from_fit;
    fn ferx_rust_predict_survival;
    fn ferx_rust_predict_survival_from_fit;
    fn ferx_rust_vpc_tte;
    fn ferx_rust_vpc_tte_from_fit;
    fn ferx_rust_vpc_kmmc;
    fn ferx_rust_vpc_kmmc_from_fit;
    fn ferx_rust_vpc_cif;
    fn ferx_rust_vpc_cif_from_fit;
    fn ferx_rust_npde_from_fit;
    fn ferx_rust_sir;
    fn ferx_rust_sir_samples;
    fn ferx_rust_covariance;
    fn ferx_rust_settings_record;
    fn ferx_rust_unstated_selection;
    fn ferx_rust_fit_json_canonical;
    fn ferx_rust_take_engine_diagnostic;
    fn ferx_rust_test_panic;
    fn ferx_rust_test_fit_outcome;
    fn ferx_rust_known_blocks;
    fn ferx_rust_fit_option_keys;
    fn ferx_rust_fit_option_same;
    fn ferx_rust_known_eta_param_types;
    fn ferx_rust_known_covariance_statuses;
    fn ferx_rust_cov_labels;
    fn ferx_rust_sha256_text;
    fn ferx_rust_sha256_raw;
    fn ferx_rust_load_fit;
    fn ferx_rust_fitrx_wire_keys;
    fn ferx_rust_bic;
    fn ferx_rust_bundle_with_extras;
    fn ferx_rust_bundle_for_file;
    fn ferx_rust_bundle_with_data;
    fn ferx_rust_bundle_without_data;
    fn ferx_rust_replace_file;
    fn ferx_rust_bundle_with_sdtab;
    fn ferx_rust_bundle_without_trace;
    fn ferx_rust_test_nan_gradient_bundle;
    fn ferx_rust_stage_data_probe;
    fn ferx_rust_method_token_labels;
    fn ferx_rust_zero_fix_drops;
    fn ferx_rust_compact_theta_blocks;
    fn ferx_rust_kappa_rows;
    fn ferx_rust_fitrx_kappa_rows;
    fn ferx_rust_omega_rows;
    fn ferx_rust_structural_theta_labels;
    fn ferx_rust_fitrx_omega_rows;
    fn ferx_rust_sigma_row;
    fn ferx_rust_offdiag_corrs;
    fn ferx_rust_block_summary;
    fn ferx_rust_warning_details_canonical;
    fn ferx_rust_theta_levels_from_fit;
    fn ferx_rust_update_model;
    fn ferx_rust_eta_info_by_name;
    fn ferx_rust_classify_warnings;
    fn ferx_rust_validate_model;
    fn ferx_rust_model_data_path;
    fn ferx_rust_model_column_map;
    fn ferx_rust_model_data_selection;
    fn ferx_rust_column_match;
    fn ferx_rust_record_column;
    fn ferx_rust_model_structure;
    fn ferx_rust_model_endpoints;
    fn ferx_rust_inits_from_nca;
    fn ferx_rust_prepare_frem;
    fn ferx_rust_export_dcm;
    fn ferx_rust_bootstrap;
    fn ferx_rust_bootstrap_summarize;
    fn ferx_rust_gam_screen;
    fn ferx_rust_search_config_load;
    fn ferx_rust_search_space_parse;
    fn ferx_rust_search_coverage;
    fn ferx_rust_search_table_columns;
    fn ferx_rust_covsearch;
    fn ferx_rust_allometry;
    fn ferx_rust_modelsearch;
    fn ferx_rust_modelsearch_columns;
    fn ferx_rust_ruvsearch;
    fn ferx_rust_ruvsearch_columns;
    fn ferx_rust_covsearch_columns;
    fn ferx_rust_iivsearch;
    fn ferx_rust_iivsearch_columns;
    fn ferx_rust_iovsearch;
    fn ferx_rust_iovsearch_columns;
    fn ferx_rust_amd;
    fn ferx_rust_amd_plan;
    fn ferx_rust_amd_step_columns;
    fn ferx_rust_amd_candidate_columns;
    fn ferx_rust_globalsearch;
    fn ferx_rust_globalsearch_columns;
    fn ferx_rust_globalsearch_option_keys;
}
