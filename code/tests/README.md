# Check the workflows

From the repository root, activate the project environment and run the tests.

```bash
python -m pytest -q code/tests
```

The tests use small fixtures and can run before you curate any records.
They cover the blank-table build, sequence IDs, family screening, orthogroup
assignments, training and prediction. The family screen test uses HMMER and
is skipped if its executables are unavailable.

To check the [tiny example script](../../examples/tiny/run.sh) on its own, run
`python -m pytest -q code/tests/test_tiny_pipeline.py`. This test runs the
script in a temporary directory and checks the ingested structures and annotations,
orthogroup evidence, ESMC feature dimensions and AI scores for all three
queries. It uses the bundled embeddings and requires MMseqs2 on `PATH`.
