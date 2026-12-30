# Reusing DBG cleaner outputs during development

## Why

Repeated runs on zoo-ardbeg should use a predictable location and reuse
compatible work. During development, the user also needs a simple way to
rebuild from scratch without manually finding and deleting run directories.

## Confirmed behaviour

- Use `dbg_cleaner_output/<species>/` by default, without a timestamp or
  random suffix. For example, use `dbg_cleaner_output/saureus/`.
- With `--re-run`, reuse compatible outputs and recompute missing or
  outdated stages.
- By default or with `--clean`, remove only generated DBG cleaner outputs for the
  selected run and rebuild from scratch.
- Keep the existing runner interface, including the zoo-ardbeg wrapper.

```bash
THREADS=24 bash ./scripts/zoo-ardbeg/run_dbg_cleaner.sh saureus all
THREADS=24 bash ./scripts/zoo-ardbeg/run_dbg_cleaner.sh saureus all --re-run
```

## Out of scope

- Changing biological seed or anchor information, positional assignment
  or allele filtering.
- Modifying input files, KOVAR calculations or checkpoints.
- Deleting unrelated files or outputs for other species.
