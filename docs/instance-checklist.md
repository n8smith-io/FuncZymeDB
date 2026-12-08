# Share a family database

## For every family

- [ ] Name the family and maintainers in the README and [family description](../environment/instance.yaml). Explain what qualifies a protein for inclusion.
- [ ] Cite the source of each activity record. Identify who curated it and how names, sequence IDs and conflicting reports were resolved.
- [ ] Identify the versions of the input tables and sequence sources. Record the environment and the commands needed to rebuild the released database.
- [ ] Tell readers where to find the data, what they may redistribute and how to cite the framework and your release. Update [CITATION.cff](../CITATION.cff).

## If you publish predictions

- [ ] Identify the accepted sequences and the evidence for membership. For a profile screen, record the profile version, cutoff and calls.
- [ ] Define the substrate tasks and labels, what counts as a negative observation and how you handled untested pairs.
- [ ] Record the reference groups or model settings used by each method. Explain which related sequences you kept together during evaluation.
- [ ] Report performance on held-out groups, including the baseline, uncertainty and limits on use. If you compare methods, evaluate them on the same held-out examples.
