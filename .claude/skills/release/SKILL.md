---
name: release
description: Cut a release of the celestial workspace. Covers the release branch, the version bump, the CHANGELOG.md entry, the release PR and its CI, the release.yml dispatch that publishes to crates.io, and checking that the crates, tag, GitHub release and book all landed. Only Greg starts it, by typing /release.
disable-model-invocation: true
---

# Releasing celestial

All nine crates share the version in `[workspace.package]` in `Cargo.toml`
and release together under one tag, `vX.Y.Z`. A release goes through these
steps:

1. A PR from `release/vX.Y.Z` bumps the version and adds the CHANGELOG.md
   entry. CI runs the tests and the release check.
2. Greg squash-merges the PR.
3. Someone starts `.github/workflows/release.yml` by hand on `main`. It
   publishes each crate to crates.io, creates the tag and GitHub release, and
   starts the book build for a stable version.

crates.io never accepts the same version twice and never deletes one. A bad
release can be yanked, then fixed by a new version. Never move or reuse a tag.

`.github/scripts/release.sh` does the mechanical work: `version`, `bump`,
`notes`, `check` and `publish`. The skill, the PR check and release.yml all
call it, so a check that passes locally passes in CI. Read its header for the
details.

## What Greg decides

Greg picks the version, edits and approves the changelog, merges the PR, and
approves the `crates-io` deployment. Don't merge the PR, approve the
deployment, yank a crate or delete a branch yourself. Dispatching release.yml
is fine once Greg says to publish, because the run waits for his approval
anyway.

## Procedure

### 1. Preview

```bash
git fetch origin
.github/scripts/release.sh version     # current version
git tag -l 'v*' --sort=-v:refname | head -n 3
```

The previous release is the newest `v*` tag. Releases before the release
tooling have no tags. In that case, use the commit that set the current
version:

```bash
git log -1 --format=%h -S'version = "<current>"' origin/main -- Cargo.toml
```

List what changed in each crate since then:

```bash
for c in celestial-*; do echo "== $c"; git log --format='%h %s' <base>..origin/main -- "$c"; done
```

Many commit subjects say little ("Bug fixes", "docs updates"). Read the diffs
behind them to learn what changed for users. Then tell Greg what the release
contains, by crate, and propose a version:

- The crates are 0.x prereleases (`0.1.1-alpha.N`). Another prerelease bumps
  N.
- For a stable 0.x version, fixes take a patch version. New API or a breaking
  change takes a minor version.

Greg decides. Wait for his answer before you make the branch.

### 2. Create the release branch

Branch from `origin/main`:

```bash
git switch -c release/vX.Y.Z origin/main
```

When `git status --porcelain` shows uncommitted changes, branch in a worktree
instead, so those changes stay where they are:

```bash
git worktree add -b release/vX.Y.Z .claude/worktrees/release-vX.Y.Z origin/main
cd .claude/worktrees/release-vX.Y.Z
```

The branch name must start with `release/`. That prefix is what turns on the
`Release check` job in test.yml.

### 3. Bump the version

```bash
.github/scripts/release.sh bump X.Y.Z
```

This sets `[workspace.package] version` and the `version =` on every internal
dependency in `[workspace.dependencies]`, then updates Cargo.lock.
`cargo publish` rejects an internal dependency that has only a path, so the
two values must stay equal. The script refuses to finish when they don't.

It also rewrites the install snippets in tracked Markdown files, the lines
like `celestial-catalog = "0.1"` in the crate READMEs. A stable version gets
`"X.Y"`, and a prerelease gets the full `"X.Y.Z-pre.N"`, because a shorter
requirement doesn't match prereleases. Lines with `git =` or `path =` are left
alone. Check `git diff --stat` for the READMEs it changed.

### 4. Write the changelog entry

Insert the new section above the previous one in CHANGELOG.md, below the
introduction paragraph:

```markdown
## [0.1.1-alpha.3] - 2026-11-29

### celestial-coords

- **Breaking:** `Location::greenwich()` returns the Greenwich coordinates
  instead of (0, 0, 0).
- Apply polar motion and parallax in the observed-place chain.

### celestial-wcs

- Exact inverses for AZP and AIT. AZP with mu = -1 returns an error.
```

- Use one `### crate-name` heading per crate that changed, in the publish
  order: core, wcs, time, coords, catalog, pointing, images, ephemeris,
  solver.
- List breaking changes first in each crate, marked `**Breaking:**`, with
  what callers must change.
- Write what changed for a user of the crate. Leave out CI, refactors with no
  API effect, and how the work was done.
- Follow the writing rules in Greg's CLAUDE.md.

The heading must be exactly `## [X.Y.Z]`. `release.sh notes` finds the
section by that text, and the section becomes the GitHub release body. The
book includes CHANGELOG.md as its Changelog page, so the entry is published
there too.

Show Greg the entry and wait for his edits before you commit.

### 5. Commit and check locally

`cargo package` refuses to run with uncommitted changes, so commit first. The
repository has a pre-commit hook that runs clippy, so a commit takes a few
seconds.

```bash
git add -u                          # Cargo.toml, Cargo.lock, CHANGELOG.md, READMEs
git commit -m "Release vX.Y.Z"      # plus the attribution trailer
cargo test --workspace
.github/scripts/release.sh check
```

`check` verifies the version and internal requirements, the README install
snippets, the changelog entry, that `origin` has no `vX.Y.Z` tag, and that
crates.io doesn't have the version yet. It then runs
`cargo package --workspace` and compares each `.crate` file with the
crates.io limit of 10 MiB. It prints a warning for a crate crates.io has never
seen. See "A crate that crates.io has never seen"
below. Fix a failure with another commit on the branch.

### 6. Push and open the PR

```bash
git push -u origin release/vX.Y.Z   # origin only, never ai-work
.github/scripts/release.sh notes X.Y.Z > "$TMPDIR/notes.md"
gh pr create --base main --head release/vX.Y.Z --title "Release vX.Y.Z" --body-file "$TMPDIR/notes.md"
```

Add a last line to the body saying the PR bumps the workspace to X.Y.Z and
that release.yml publishes it after merge.

### 7. Watch the PR's CI

The PR runs Clippy, Test and coverage, and Release check. Watch them from a
background command, not by polling:

```bash
gh pr checks <number> --watch --fail-fast
```

Fix a failure on the release branch and push again. When everything passes,
tell Greg the PR is ready to merge, with its URL.

### 8. After Greg merges

Squash merging makes a new commit on `main`. release.yml refuses to run until
the push run of Rust CI on that commit succeeds:

```bash
git fetch origin
gh run list --commit "$(git rev-parse origin/main)" --event push --json name,status,conclusion
```

### 9. Publish

When Greg says to publish, dispatch the workflow. Greg can also do it from
the Actions tab.

```bash
gh workflow run release.yml --ref main
gh run list --workflow release.yml --limit 1 --json databaseId,url
```

Give Greg the run URL. The `Publish to crates.io` job waits for him to
approve the `crates-io` deployment ("Review deployments" on the run page).
Watch the run from a background command:

```bash
gh run watch <run id> --exit-status
```

Publishing runs the crates back to back. crates.io allows a burst of 30 new
versions, so nine crates don't hit its rate limit. A 429 response makes the
script wait until the time crates.io gives, then retry. The run takes about as
long as building the nine crates.

### 10. Verify and clean up

```bash
for c in core wcs time coords catalog pointing images ephemeris solver; do
  printf 'celestial-%s: ' "$c"
  curl -s -A 'celestial-release' "https://index.crates.io/ce/le/celestial-$c" | tail -n 1 | jq -r .vers
done
gh release view vX.Y.Z --json tagName,isPrerelease,url
```

A stable version also starts the Book workflow. Check that
`https://gaker.github.io/celestial/vX.Y/` loads. Prereleases don't publish a
book.

Switch back to `main` and pull. If you made a worktree, remove it with
`git worktree remove .claude/worktrees/release-vX.Y.Z`. The repository doesn't
delete merged branches, so ask Greg before you delete `release/vX.Y.Z`.

Tell Greg where to look: the GitHub release URL, `https://crates.io/crates/<name>`
for each crate, and the book URL for a stable version.

## When something fails

| Failure | What to do |
| --- | --- |
| `Check the release` fails | Nothing was published. Fix the cause on `main` with a new PR, then dispatch again. |
| `Publish to crates.io` stops partway, including a job timeout | The crates already published stay. Dispatch again with `-f resume=true`. The script skips crates crates.io already has. |
| A crate fails to build or package after others published | The published crates can't change. Tell Greg. Usually the fix is to yank the published crates of this version and release the next version. |
| `Tag and create the GitHub release` fails | Every crate is on crates.io. Dispatch again with `-f resume=true`. The publish job skips everything and the tag step runs again. |
| The book didn't publish | Run `gh workflow run book.yml --ref main -f ref=vX.Y.Z`. |

Yanking is `cargo yank --version X.Y.Z celestial-<name>` from Greg's machine.
Only do it when Greg asks.

## A crate that crates.io has never seen

Trusted publishing is configured per crate, and only for a crate that already
exists on crates.io. release.yml therefore refuses to publish a new crate.
Publish that release from Greg's machine instead. This was required for the
first release with release tooling, because `celestial-solver` had never
been published.

1. After the release PR merges, check out the merge commit with
   `git switch main && git pull`. When `main` has uncommitted changes, use a
   worktree instead:
   `git worktree add --detach .claude/worktrees/publish-vX.Y.Z origin/main`.
2. Greg runs `cargo login` with a crates.io token that has the
   publish-new and publish-update scopes.
3. In that checkout, Greg runs `.github/scripts/release.sh publish`. It
   publishes in dependency order with the same retries as CI.
4. Add trusted publishing for the new crate (setup step 2 below).
5. Dispatch release.yml with `-f resume=true`. The run publishes nothing and
   creates the tag, the GitHub release and the book.

## One-time setup

Check this before the first release that uses release.yml, and again when a
crate or a maintainer is added. Changing repository or crates.io settings is
Greg's call, so show him the command or link and run it only on his OK.

1. **`crates-io` environment.** It must require a reviewer and allow only
   `main`. Check it:

   ```bash
   gh api repos/gaker/celestial/environments/crates-io \
     --jq '{rules: [.protection_rules[].type], branches: .deployment_branch_policy}'
   ```

   Set it up at <https://github.com/gaker/celestial/settings/environments>:
   required reviewer `gaker`, deployment branches "Selected branches" with
   `main`. The same with gh:

   ```bash
   id=$(gh api users/gaker --jq .id)
   gh api -X PUT repos/gaker/celestial/environments/crates-io --input - <<EOF
   {"reviewers": [{"type": "User", "id": $id}],
    "deployment_branch_policy": {"protected_branches": false, "custom_branch_policies": true}}
   EOF
   gh api -X POST repos/gaker/celestial/environments/crates-io/deployment-branch-policies \
     -f name=main -f type=branch
   ```

2. **Trusted publishing on crates.io.** Each crate needs it at
   `https://crates.io/crates/<name>/settings`, under Trusted Publishing, then
   Add, then GitHub, with these values:
   - owner `gaker`
   - repository `celestial`
   - workflow `release.yml`
   - environment `crates-io`

   Without it, the publish job fails when it requests a token, before
   anything is published.

3. **Adding a maintainer.** Add their login to `RELEASERS` in release.yml and
   make them a required reviewer on `crates-io`. They also need to be a
   crates.io owner only if they will publish from their own machine.
