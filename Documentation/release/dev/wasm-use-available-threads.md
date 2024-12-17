## WASM thread handling

On WASM, we cannot expect the number of available threads to equal the
hardware concurrency. Instead, we now as for the number of available
threads.
