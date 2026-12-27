# CLAUDE.md

Mixed radix decimation in time FFT and a short time Fourier
transform in JavaScript, without any dependencies. The sister project
[jfft](https://github.com/xdsopl/jfft) is the same code in Java: keep
algorithm changes in step between the two.

## Commands

- `make test` runs the test bench for many common lengths.
- `node testbench.mjs 420` tests and benchmarks a single length.
- `make sweep` plots the STFT of a frequency sweep, needs gnuplot.

## Files

- `fft.mjs`: the transform. `dit()` picks the radix, `radixN()` recurses and
  applies the twiddle factors, `fwdN()` and `dft2()` are the butterflies.
- `stft.mjs`: windows and folds `length * overlap` samples, then transforms.
  `push()` returns true when a new `power` spectrum is ready.
- `complex.mjs`: mutable complex numbers, `utils.mjs`: window and filter helpers.
- `testbench.mjs`, `sweep.mjs`, `sweep.gp`: tests and plotting.

## Things to know

- Any length works. The factors 2, 3 and 4 have their own butterflies, larger primes
  share `radixP()` and `dftP()`, which take quadratic time in the prime.
- Input and output must be different arrays, in-place transforms are not supported.
- The STFT outputs every `hop` samples, `length` by default. Bins are about two
  bins wide, so a hop of `length / 2` is needed to not miss short bursts.
- `forward()` and `backward()` are both unscaled: scale by `1 / length` after a round trip.
- `Complex` methods modify and return `this`. Reuse the preallocated temporaries
  instead of allocating in the transform.
- The test bench checks the round trip and, up to a length of 1024, also compares
  with a direct DFT.

## Style

- Indent with tabs, no braces around single statements.
- Start each source file with the short description and copyright comment.

## Commits

- Short, lower case, one line subjects, like the existing history.
- One logical change per commit.
- Commits made by Claude use the author `Claude <noreply@anthropic.com>`. The
  maintainer applies the patches with `git am` and stays the committer.
- No `Co-Authored-By` lines and no session links in commit messages.
