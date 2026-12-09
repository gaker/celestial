#!/usr/bin/env bash
# Release helper for the celestial workspace. The release skill, the release
# check in test.yml and release.yml all run it, so a release is validated and
# published the same way everywhere.
#
#   release.sh version           print the workspace version
#   release.sh bump X.Y.Z        set the workspace version, the internal
#                                dependency versions and the requirements in
#                                Markdown install snippets, and update
#                                Cargo.lock
#   release.sh notes X.Y.Z       print the CHANGELOG.md section for X.Y.Z
#   release.sh check [--resume]  validate the workspace for a release of its
#                                current version, then package every crate
#   release.sh publish           publish each crate that crates.io doesn't
#                                have at this version, in dependency order
#
# check fails when crates.io already has any crate at this version. With
# --resume it accepts that, for finishing a release that stopped partway.
#
# publish runs cargo publish for each crate in dependency order. cargo returns
# once the crate is in the index, so the next crate can depend on it. A release
# of new versions stays under the crates.io burst of 30, so publish does not
# wait between crates. When crates.io rate-limits a publish (HTTP 429), it
# waits until the time crates.io gives and retries, at most RATE_LIMIT_RETRIES
# times (default 3). In GitHub
# Actions with id-token: write, it requests a crates.io trusted publishing
# token before each crate and revokes it afterwards, because one token expires
# after 30 minutes. Elsewhere it uses the credentials from `cargo login`.
#
# Written for bash 3.2, which macOS ships.
set -euo pipefail

readonly CRATE_SIZE_LIMIT=$((10 * 1024 * 1024))
readonly USER_AGENT="celestial-release (https://github.com/gaker/celestial)"
readonly TOKENS_URL="https://crates.io/api/v1/trusted_publishing/tokens"
readonly SEMVER='^[0-9]+\.[0-9]+\.[0-9]+(-[0-9A-Za-z.-]+)?$'
RATE_LIMIT_RETRIES=${RATE_LIMIT_RETRIES:-3}

die() {
  printf 'error: %s\n' "$*" >&2
  exit 1
}

usage() {
  cat >&2 <<'USAGE'
usage: release.sh version
       release.sh bump X.Y.Z
       release.sh notes X.Y.Z
       release.sh check [--resume]
       release.sh publish
USAGE
  exit 2
}

metadata() {
  cargo metadata --format-version 1 --no-deps --locked
}

workspace_version() {
  metadata | jq -r '[.packages[].version] | unique
    | if length == 1 then .[0]
      else error("the crates have different versions: \(join(", "))") end'
}

# Crates that publish, dependencies first. tsort fails on a dependency cycle.
publish_order() {
  metadata | jq -r '
    [.packages[] | select(.publish != []) | .name] as $members
    | .packages[] | select(.publish != []) | .name as $crate
    | "\($crate) \($crate)",
      (.dependencies[]
        | select(.name != $crate and (.name as $dep | $members | index($dep)))
        | "\(.name) \($crate)")' | tsort
}

# cargo publish rejects a dependency on a workspace crate that has only a path.
# A path-only dev-dependency is allowed because cargo drops it from the package.
check_internal_requirements() {
  local version=$1 bad
  bad=$(metadata | jq -r --arg req "^$version" '
    [.packages[].name] as $members
    | .packages[] | .name as $crate | .dependencies[]
    | select(.name as $dep | $members | index($dep))
    | select(.kind != "dev" or .req != "*")
    | select(.req != $req)
    | "  \($crate) -> \(.name) (\(.kind // "normal")) requires \(.req)"')
  [[ -z $bad ]] || die "internal dependencies must require ^$version:
$bad"
}

changelog_section() {
  awk -v heading="## [$1]" '
    index($0, heading) == 1 { found = 1; next }
    found && /^## / { exit }
    found { print }' CHANGELOG.md
}

notes() {
  local version=$1 body
  [[ -f CHANGELOG.md ]] || die "CHANGELOG.md is missing"
  body=$(changelog_section "$version")
  [[ $body =~ [^[:space:]] ]] || die "CHANGELOG.md has no entries under '## [$version]'"
  printf '%s\n' "$body"
}

check_tag_absent() {
  local tag="v$1" status=0
  git ls-remote --exit-code --tags origin "refs/tags/$tag" > /dev/null || status=$?
  case $status in
    0) die "origin already has the tag $tag" ;;
    2) ;;
    *) die "git ls-remote origin failed with status $status" ;;
  esac
}

# Sparse index path for a crate name of four or more characters.
index_path() {
  local name=$1
  (( ${#name} >= 4 )) || die "index_path handles names of 4+ characters, not '$name'"
  printf '%s/%s/%s' "${name:0:2}" "${name:2:2}" "$name"
}

# Prints "published" when crates.io has this version of the crate, "absent"
# when it has the crate but not this version, and "new" when it has no crate
# with this name.
registry_state() {
  local name=$1 version=$2 body status
  body=$(mktemp)
  status=$(curl -sS -o "$body" -w '%{http_code}' -A "$USER_AGENT" \
    "https://index.crates.io/$(index_path "$name")") || {
    rm -f "$body"
    die "could not reach the crates.io index for $name"
  }
  case $status in
    200)
      if jq -e --arg v "$version" 'select(.vers == $v)' "$body" > /dev/null; then
        echo published
      else
        echo absent
      fi
      ;;
    404) echo new ;;
    *)
      rm -f "$body"
      die "the crates.io index returned HTTP $status for $name"
      ;;
  esac
  rm -f "$body"
}

# Prints one "<crate> <state>" line per crate, in publish order.
registry_states() {
  local version=$1 order crate state
  order=$(publish_order) || return 1
  for crate in $order; do
    state=$(registry_state "$crate" "$version") || return 1
    echo "$crate $state"
  done
}

check_registry() {
  local version=$1 resume=$2 states
  states=$(registry_states "$version") || exit 1
  printf 'crates.io state at %s:\n%s\n' "$version" "$(sed 's/^/  /' <<< "$states")"
  if grep -q ' new$' <<< "$states"; then
    echo "warning: a crate marked new has never been published. Trusted" \
      "publishing works only for existing crates, so release.yml can't" \
      "publish it. Publish this release from a maintainer machine."
  fi
  if [[ $resume == false ]] && grep -q ' published$' <<< "$states"; then
    die "crates.io already has $version of a crate. Bump the version, or pass --resume to finish an interrupted release."
  fi
  if ! grep -qv ' published$' <<< "$states"; then
    echo "every crate is already on crates.io at $version"
  fi
}

check_package_sizes() {
  local version=$1 dir order crate file size
  dir="$(metadata | jq -r .target_directory)/package"
  order=$(publish_order) || exit 1
  for crate in $order; do
    file="$dir/$crate-$version.crate"
    [[ -f $file ]] || die "cargo package did not write $file"
    size=$(wc -c < "$file" | tr -d ' ')
    printf '  %-22s %6d KiB\n' "$crate" $((size / 1024))
    (( size <= CRATE_SIZE_LIMIT )) ||
      die "$crate is $size bytes, over the crates.io limit of $CRATE_SIZE_LIMIT"
  done
}

# The requirement that install snippets in Markdown give, such as
# `celestial-core = "0.5"`. A prerelease needs the full version, because a
# shorter requirement does not match prereleases.
docs_requirement() {
  local version=$1
  if [[ $version == *-* ]]; then
    echo "$version"
  else
    echo "${version%.*}"
  fi
}

readonly DOCS_SNIPPET='^celestial-[a-z]+ = "'

check_docs_requirements() {
  local req bad
  req=$(docs_requirement "$1")
  bad=$(git grep -nE "$DOCS_SNIPPET" -- '*.md' | grep -vF "= \"$req\"" || true)
  [[ -z $bad ]] ||
    die "these Markdown install snippets do not require \"$req\" (release.sh bump sets them):"$'\n'"$bad"
}

check() {
  local resume=false version
  case ${1:-} in
    --resume) resume=true ;;
    "") ;;
    *) usage ;;
  esac
  version=$(workspace_version)
  [[ $version =~ $SEMVER ]] || die "workspace version '$version' is not semver"
  echo "Checking release $version"
  check_internal_requirements "$version"
  check_docs_requirements "$version"
  notes "$version" > /dev/null
  check_tag_absent "$version"
  check_registry "$version" "$resume"
  echo "Packaging every crate"
  cargo package --workspace --locked
  echo "Package sizes:"
  check_package_sizes "$version"
  echo "Release $version passed every check"
}

bump_docs_requirements() {
  local req file
  req=$(docs_requirement "$1")
  for file in $(git grep -lE "$DOCS_SNIPPET" -- '*.md' || true); do
    sed -i.bak -E "s/^(celestial-[a-z]+ = )\"[^\"]*\"/\1\"$req\"/" "$file"
    rm "$file.bak"
  done
  check_docs_requirements "$1"
}

bump() {
  local new=$1 old pattern
  [[ $new =~ $SEMVER ]] || die "'$new' is not a semver version"
  old=$(workspace_version)
  [[ $new != "$old" ]] || die "the workspace is already at $new"
  pattern=${old//./\\.}
  # The only top-level `version = ` line in the root manifest is the one in
  # [workspace.package]. Internal dependencies are the inline tables with a
  # version and a path.
  sed -i.bak -E \
    -e "s/^version = \"$pattern\"$/version = \"$new\"/" \
    -e "s/^(celestial-[a-z]+ = \{ version = )\"$pattern\"(, path = )/\1\"$new\"\2/" \
    Cargo.toml
  rm Cargo.toml.bak
  cargo update --workspace
  [[ $(workspace_version) == "$new" ]] || die "Cargo.toml still has version $(workspace_version)"
  check_internal_requirements "$new"
  bump_docs_requirements "$new"
  echo "Bumped $old -> $new"
}

in_github_actions() {
  [[ -n ${GITHUB_ACTIONS:-} ]]
}

trusted_publishing_token() {
  local jwt token
  [[ -n ${ACTIONS_ID_TOKEN_REQUEST_URL:-} ]] ||
    die "release.yml must grant id-token: write to the publish job"
  jwt=$(curl -sS --fail-with-body \
    -H "Authorization: Bearer $ACTIONS_ID_TOKEN_REQUEST_TOKEN" \
    "$ACTIONS_ID_TOKEN_REQUEST_URL&audience=crates.io" | jq -r .value)
  token=$(jq -n --arg jwt "$jwt" '{jwt: $jwt}' |
    curl -sS --fail-with-body -A "$USER_AGENT" \
      -H 'Content-Type: application/json' --data @- "$TOKENS_URL" | jq -r .token)
  [[ -n $token && $token != null ]] || die "crates.io returned no trusted publishing token"
  printf '%s' "$token"
}

revoke_token() {
  curl -sS --fail-with-body -X DELETE -A "$USER_AGENT" \
    -H "Authorization: Bearer $1" "$TOKENS_URL" > /dev/null ||
    echo "::warning::Could not revoke a trusted publishing token. It expires 30 minutes after it was issued."
}

# Seconds from now until an HTTP date, using GNU date or BSD date.
seconds_until() {
  local target
  target=$(date -u -d "$1" +%s 2> /dev/null ||
    date -u -j -f '%a, %d %b %Y %T GMT' "$1" +%s 2> /dev/null) || return 1
  echo $((target - $(date -u +%s)))
}

# crates.io says when to retry in the 429 message. Without that, wait the
# refill time for one new crate, which is the longest crates.io uses.
rate_limit_wait() {
  local when seconds
  when=$(sed -n 's/.*Please try again after \(.* GMT\).*/\1/p' "$1" | head -n 1)
  if [[ -n $when ]] && seconds=$(seconds_until "$when") && (( seconds > 0 )); then
    echo $((seconds + 15))
  else
    echo 600
  fi
}

cargo_publish() {
  local crate=$1 log=$2 token status=0
  if ! in_github_actions; then
    cargo publish --locked -p "$crate" 2>&1 | tee "$log"
    return
  fi
  # publish_crate calls this in an if condition, where set -e doesn't apply.
  token=$(trusted_publishing_token) || return 1
  echo "::add-mask::$token"
  CARGO_REGISTRY_TOKEN=$token cargo publish --locked -p "$crate" 2>&1 | tee "$log" || status=$?
  revoke_token "$token"
  return "$status"
}

publish_crate() {
  local crate=$1 version=$2 log attempt delay
  log=$(mktemp)
  for (( attempt = 0; attempt <= RATE_LIMIT_RETRIES; attempt++ )); do
    echo "Publishing $crate $version"
    if cargo_publish "$crate" "$log"; then
      rm -f "$log"
      return
    fi
    # cargo can fail while it waits for the index after a successful upload.
    if [[ $(registry_state "$crate" "$version") == published ]]; then
      echo "crates.io has $crate $version, continuing"
      rm -f "$log"
      return
    fi
    if ! grep -q 'status 429' "$log"; then
      rm -f "$log"
      die "cargo publish failed for $crate"
    fi
    delay=$(rate_limit_wait "$log")
    echo "crates.io rate-limited $crate. Waiting ${delay}s before retrying."
    sleep "$delay"
  done
  rm -f "$log"
  die "crates.io still rate-limits $crate after $RATE_LIMIT_RETRIES retries"
}

publish() {
  local version states pending crate
  version=$(workspace_version)
  states=$(registry_states "$version") || exit 1
  if in_github_actions && grep -q ' new$' <<< "$states"; then
    die "crates.io has never seen: $(grep ' new$' <<< "$states" | cut -d' ' -f1 | tr '\n' ' ')
Trusted publishing works only for existing crates. Publish this release from a maintainer machine with release.sh publish."
  fi
  pending=$(grep -v ' published$' <<< "$states" | cut -d' ' -f1 || true)
  grep ' published$' <<< "$states" | cut -d' ' -f1 | sed "s/$/ $version is already on crates.io, skipping/" || true
  for crate in $pending; do
    publish_crate "$crate" "$version"
  done
  echo "Every crate is on crates.io at $version"
}

main() {
  cd "$(git rev-parse --show-toplevel)"
  case ${1:-} in
    version) workspace_version ;;
    bump) [[ $# -eq 2 ]] || usage; bump "$2" ;;
    notes) [[ $# -eq 2 ]] || usage; notes "$2" ;;
    check) shift; check "$@" ;;
    publish) [[ $# -eq 1 ]] || usage; publish ;;
    *) usage ;;
  esac
}

main "$@"
