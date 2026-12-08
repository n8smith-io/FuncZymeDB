# Data for your family

Edit the working tables in `data/database/`. The [blank tables and field
guide](database/templates/README.md) stay in `data/database/templates/` so you
can refer back to their headers. Keep the curated inputs you can redistribute
under version control, along with their sources and any manual sequence or
merge decisions needed to reproduce the database.

The database builder also writes its JSON and FASTA to `data/database/`.
Git ignores the generated `funczymedb*.json` and `funczymedb*.fa` files there.
An orthology project supplies its reference sequences and orthogroup table
under `data/orthology/` in the example commands. Check which inputs you are
adding, especially downloaded references and workbooks.

Use `results/` for generated reports and predictions and `scratch/` for
temporary work. For large or restricted inputs, record the source, version
and retrieval instructions. If you archive a dataset separately, link to its
release and record its checksum so a reader can identify the exact files.
