# Check the workflows

From the repository root, activate the project environment and run the tests.

```bash
python -m pytest -q code/tests
```

The tests use small fixtures and can run before you curate any records.
They cover the blank-table build, sequence IDs, family screening, orthogroup
assignments, training and prediction. The family screen test uses HMMER and
is skipped if its executables are unavailable.
