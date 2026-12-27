# GraphCombinations C-ABI

Standalone C-ABI shared library (`libgraphcombinations.so` / `.dylib` / `.dll`) compiled from
`GraphCombinations.jl` using Julia 1.12+ and `JuliaC` with `--trim=safe`.

All C-ABI entrypoints and GC root pinning are isolated inside `cabi/`; core
`GraphCombinations.jl` retains zero global mutable state and zero additional dependencies.

## Building and running the C smoke test

From the repository root:

```bash
make cabi
```

This builds a self-contained bundle under `build/cabi/` (`build/cabi/lib/libgraphcombinations.so`
and bundled trimmed Julia runtime libraries), compiles `cabi/test/smoke.c` with
`cc -O2 -Wall -Werror`, and runs the smoke test binary.

## API overview

Include `cabi/include/graphcombinations.h`. All graph inputs use 0-based CSR arrays
(`offsets` of length `n + 1`, `targets` of length `m = offsets[n]`, and optional `NULL`
`vcolors`, `ecolors`, `mults`). For undirected graphs (`directed == 0`), supply each
undirected edge `{u, v}` once (either orientation is normalized and duplicate entries sum
their multiplicities).

- `gc_workspace_create(initial_capacity)` / `gc_workspace_destroy(ws)`: manage a reusable
  single-threaded workspace (create one workspace per thread for parallel workloads).
- `gc_canonicalize_csr(...)`: canonical vertex permutation, inverse rank, exact `uint64_t`
  group order (`0` on `uint64_t` overflow), `log10(|Aut(G)|)`, and optional exact `uint64_t`
  order factors.
- `gc_canonical_hash128_csr(...)`: deterministic 128-bit canonical hash `(hash_lo, hash_hi)`.
- `gc_automorphism_group_csr(...)` + `gc_workspace_copy_last_generators(...)`: orbits, group
  order, and two-phase cached sparse generator CSR export without recomputation.
- `gc_is_isomorphic_csr(...)`: exact isomorphism test with optional witness permutation.

## Usage examples

### C / C++

```c
#include "graphcombinations.h"
#include <stdio.h>

int main(void) {
    gc_workspace_t* ws = gc_workspace_create(16);
    int32_t offsets[5] = {0, 2, 3, 4, 4};
    int32_t targets[4] = {1, 3, 2, 3};
    int32_t perm[4];
    uint64_t order = 0;

    if (gc_canonicalize_csr(ws, 4, 0, offsets, targets, NULL, NULL, NULL,
                            perm, NULL, &order, NULL, NULL, 0, NULL) == GC_OK) {
        printf("|Aut(C4)| = %llu\n", (unsigned long long)order);
    }
    gc_workspace_destroy(ws);
    return 0;
}
```

Compile and link against the bundle:

```bash
cc -O2 -Icabi/include example.c -Lbuild/cabi/lib -lgraphcombinations \
   -Wl,-rpath,'$ORIGIN/build/cabi/lib' -lm -o example
```

### Python (`ctypes`)

```python
import ctypes

lib = ctypes.CDLL("./build/cabi/lib/libgraphcombinations.so")
lib.gc_workspace_create.argtypes = [ctypes.c_int32]
lib.gc_workspace_create.restype = ctypes.c_void_p
lib.gc_workspace_destroy.argtypes = [ctypes.c_void_p]
lib.gc_canonical_hash128_csr.argtypes = [
    ctypes.c_void_p, ctypes.c_int32, ctypes.c_uint8,
    ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
    ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
    ctypes.POINTER(ctypes.c_int32),
    ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64),
]
lib.gc_canonical_hash128_csr.restype = ctypes.c_int32

ws = lib.gc_workspace_create(16)
offsets = (ctypes.c_int32 * 5)(0, 2, 3, 4, 4)
targets = (ctypes.c_int32 * 4)(1, 3, 2, 3)
hlo, hhi = ctypes.c_uint64(), ctypes.c_uint64()
assert lib.gc_canonical_hash128_csr(ws, 4, 0, offsets, targets, None, None, None,
                                    ctypes.byref(hlo), ctypes.byref(hhi)) == 0
print(f"hash128 = {hhi.value:016x}{hlo.value:016x}")
lib.gc_workspace_destroy(ws)
```

### Rust (FFI)

```rust
use std::ffi::c_void;
use std::ptr;

#[link(name = "graphcombinations")]
extern "C" {
    fn gc_workspace_create(initial_capacity: i32) -> *mut c_void;
    fn gc_workspace_destroy(ws: *mut c_void);
    fn gc_canonical_hash128_csr(
        ws: *mut c_void, n: i32, directed: u8,
        offsets: *const i32, targets: *const i32,
        vcolors: *const i32, ecolors: *const i32, mults: *const i32,
        hash_lo_out: *mut u64, hash_hi_out: *mut u64,
    ) -> i32;
}

fn main() {
    unsafe {
        let ws = gc_workspace_create(16);
        let offsets = [0i32, 2, 3, 4, 4];
        let targets = [1i32, 3, 2, 3];
        let (mut lo, mut hi) = (0u64, 0u64);
        let st = gc_canonical_hash128_csr(
            ws, 4, 0, offsets.as_ptr(), targets.as_ptr(),
            ptr::null(), ptr::null(), ptr::null(), &mut lo, &mut hi,
        );
        assert_eq!(st, 0);
        println!("hash128 = {:016x}{:016x}", hi, lo);
        gc_workspace_destroy(ws);
    }
}
```
