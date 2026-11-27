//! Whether rayon's global pool may be used from this process.
//!
//! After `fork()` (Python's `multiprocessing` default on Linux) the child inherits rayon's pool
//! bookkeeping but none of its threads, so a parallel call would wait forever. The pool is only
//! used in the process that first asked for it; a forked child computes on its own thread.
use std::sync::OnceLock;

static OWNER: OnceLock<u32> = OnceLock::new();

pub fn parallel_ok() -> bool {
    *OWNER.get_or_init(std::process::id) == std::process::id()
}
