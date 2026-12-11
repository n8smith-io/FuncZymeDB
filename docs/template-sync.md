# Sharing family-neutral fixes with the FuncZymeDB template

Use focused commits and normal Git patch transfer. Keep reusable builder code,
its tests, and its methods documentation in a commit separate from family data,
workbook adapters, instance configuration, and analysis outputs. The template is
`git@github.com:n8smith-io/FuncZymeDB.git`.

Shared fixes must preserve the established ID convention, accession priority,
JSON field types, missing-value representation, and grouping policy. A bug found
in one family does not justify changing those contracts. Include compatibility
tests for both raw and already species-qualified enzyme names.

For future shared development, start a branch in a clean template checkout,
implement and test the fix, and merge its reviewed pull request there. In a family
instance, configure a `template` remote once, then fetch and replay the selected
shared commit on a branch:

```bash
git remote add template git@github.com:n8smith-io/FuncZymeDB.git
git fetch template
git switch -c fix/import-template-change
git cherry-pick -x <template-commit>
```

Run these commands from a clean working tree; use an isolated checkout when
unrelated work is in progress. `cherry-pick` replays the selected commit, and `-x`
records its source commit for traceability between repositories. A whole-tree
merge is unnecessary. See the [Git cherry-pick documentation](https://git-scm.com/docs/git-cherry-pick).

When a fix originates in a family instance, isolate the generic changes in their
own commit. Fetch the instance branch into a clean template checkout and apply
that commit with `git cherry-pick -x`. Resolve conflicts in the shared code,
run the template tests, and review the resulting diff before creating a PR.
Do not bring the family's README, curated tables, or workbook importer with it.
If an existing change already mixes those concerns, prepare a focused commit
in an isolated template checkout instead of replaying the mixed commit.

A patch file is an alternative when the branch has not been published:

```bash
# In the checkout holding the focused generic commit:
git format-patch -1 --stdout HEAD > /tmp/funczymedb-fix.patch

# In a clean template checkout:
git switch -c fix/import-database-fix
git am --3way /tmp/funczymedb-fix.patch
python -m pytest -q code/tests
```

`format-patch` exports the commit; `git am` imports its patch and commit metadata.
See [format-patch](https://git-scm.com/docs/git-format-patch) and
[git am](https://git-scm.com/docs/git-am). This transfers a commit without
requiring the repositories to share a merge history.

Each transfer should record the source commit, receiving commit/PR, changed
paths, and checks run. Avoid automatically copying whole directories: family
instances can legitimately diverge. Pull shared fixes into each instance after
they land upstream, test against that instance's inputs, and resolve conflicts
explicitly. If equivalent changes are already present locally, compare their
diffs before replaying them; do not blindly reapply them.
