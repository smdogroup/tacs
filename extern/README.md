# External code

## A2D

`a2d` is a copy of [A2D](https://github.com/smdogroup/a2d), a header-only automatic differentiation library.
Its files are tracked in TACS like any others, so cloning, pulling, building and working on TACS need no extra steps.

**You only need the `git subtree` commands below if you want to change the version of A2D that TACS uses.**

### Changing the A2D version

On a new branch with no uncommitted changes, run this from the root TACS directory:

    git subtree pull --prefix=extern/a2d https://github.com/smdogroup/a2d.git main --squash

To import a specific version, replace `main` with a tag or a full commit hash.
Then run `make clean`, rebuild TACS and run the tests, because the makefiles don't detect header changes.

When the pull request is merged into TACS, keep the `git-subtree-dir` and `git-subtree-split` lines in the commit message.
GitHub includes them by default, even for a squash merge.
`git subtree` and the A2D check in CI use them to find the A2D commit that was imported.

### Changing the A2D code

Make the change in the A2D repository first, then update the copy here.
CI fails if `extern/a2d` differs from the A2D commit it was imported from.

### If the `git-subtree` lines were lost

`git subtree pull` then fails with `can't squash-merge: 'extern/a2d' was never added`.
To fix it, remove A2D and add it again:

    git rm -r extern/a2d
    git commit -m "Remove A2D before adding it again"
    git subtree add --prefix=extern/a2d https://github.com/smdogroup/a2d.git main --squash
