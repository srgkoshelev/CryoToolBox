# Tests

Run everything from the repository root:

```sh
python -m unittest -q
```

- Each file covers one module of the package.
- `common.py` holds the shared units, helpers and backend checks.
- `@known_defect("ID")` marks a test of correct behaviour that the package does
  not meet yet. The ID refers to the findings list of the development plan. The
  run reports these as "expected failures". When a defect is fixed, the run
  fails until the marker is removed.
- REFPROP and HEPROP tests are skipped when the library is not available.
