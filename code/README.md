# Workflow guides

Run the commands in these guides from the repository root in the
`funczymedb` environment.

| Guide | When to use it |
| --- | --- |
| [Build the database](database/methods.md) | Turn activity and compound tables into a searchable JSON file. Add sequences to produce the protein FASTA. |
| [Screen for family membership](family_membership/methods.md) | Apply your family's profile and cutoff to characterized proteins or queries. |
| [Predict by orthogroup](orthology/methods.md) | Assign proteins to groups of related genes and transfer observations from characterized group members. |
| [Predict from protein sequences](machine_learning/methods.md) | Train and evaluate a model for each substrate label, then score new sequences. |

The [tests](tests/README.md) use small examples to check the workflows.
