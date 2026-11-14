# Demo Checkpointing Counts

This directory is a standalone checkpointing demo.  The counts printed by
`main.c` describe only the `demo_checkpointing` convention and should not be
read as Tapenade `modelling_b()` counts.

In this demo:

- `nt` denotes stored time states `0..nt-1`.
- The initial forward pass advances from state `0` to state `nt-1`, so it has
  `nt-1` forward transitions.
- `actual forward steps used` counts the initial forward transitions plus all
  recomputed forward transitions during checkpointing.
- `actual reverse steps in this demo convention` counts calls to
  `adjoint_backward()`.
- `actual total in this demo convention` is the sum of the two demo-local
  counts above.

These numbers are useful for validating the demo checkpointing algorithm
itself.  They are not normalized to any external package's loop-counting
convention.

Build and run:

```sh
make
./main nt=20 nc=5
```
