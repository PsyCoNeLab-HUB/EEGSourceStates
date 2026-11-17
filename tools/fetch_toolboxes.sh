#!/usr/bin/env bash
# Fetch the toolboxes of the pipeline at the versions validated with it
# (toolbox_manifest.m), into the folder setup_toolboxes looks in.
#
# Usage (bash, git, curl, unzip and patch: on Windows, Git Bash):
#   bash tools/fetch_toolboxes.sh [destination] [--static] [--dry-run]
#   destination: default Toolboxes next to the pipeline's folder (S.toolboxes,
#   wherever the script is run from); --static: only the
#   toolboxes of a static-only run (S.dynamic = false: FieldTrip, Brainstorm,
#   restingIAF); --dry-run prints the commands only.
#
# Pinned: FieldTrip commit 0beabe6 (3 April 2023: the validated copy, found
# by content; about 400 MB to download, which can take half an hour),
# Brainstorm 3.250107 (commit 69bbf53; doc/version.txt gets the line that
# Brainstorm's zip adds, so the copy matches the validated one file by
# file; tools/brainstorm_base64_952475b.patch adds Brainstorm's own fix of
# 13 October 2026, commit 952475b, without which it cannot read the GIfTI
# surfaces of CAT12 with Java 9 or later: tools/make_anatomy.m; and
# java/brainstorm.jar, which Brainstorm's git repository lacks and its zip
# has: from the bst-java repository at commit e931f54 (10 December 2024),
# the same file as the validated jar (checked by SHA-256, a warning if it
# differs; the jar of bst-java's master is newer); Brainstorm needs it to
# start, for the Brainstorm tests of tests/test_reference_connectivity.m and
# tools/compare_with_brainstorm.m, not for the pipeline's own filter and
# scout functions), restingIAF (commit b25db38; only needed for individual bands and
# the spectral profile), and, with states (not with --static), BCT release
# 2019-03-03 (the zip of its website, checked by content), modkmeans.m and
# calc_fitmeas.m of the Microstate EEGlab toolbox (folder MST1.0 of commit
# a46ddd9) and CVIK (commit 22382ec). The last two are the published
# versions at the pinned commits: toolbox_reference.json lists them as
# equivalent to the validated versions (same results; cvi_index.m bridges
# CVIK's two signatures). NBS 1.2 is not
# fetched: the two functions used are included in "Analysis/fun/NBS" (the
# statistics' folder).
# Each git toolbox is fetched as one commit (no history). A download or
# patch that fails stops the script with a message and leaves no partial
# folder behind (a later run fetches it again); a folder that exists is
# left as it is (an empty one is an error). Afterwards,
# setup_toolboxes compares every toolbox with the validated files
# (toolbox_reference.json) and names any that differ: run in MATLAB
#   S = pipeline_settings(); S.toolboxes = '<destination>';
#   S = setup_toolboxes(S); disp(S.versions.toolboxes(:, {'toolbox', 'status'}))
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
DEST="$(dirname "$(dirname "$HERE")")/Toolboxes"   # next to the pipeline's folder (S.toolboxes)
DRY=0
STATIC=0
for a in "$@"; do
  case "$a" in
    --dry-run) DRY=1 ;;
    --static) STATIC=1 ;;
    *) DEST="$a" ;;
  esac
done
FIELDTRIP_REV="${FIELDTRIP_REV:-0beabe62dd34bc64d3ccbdb0ebbb0d86d2ed7aff}"
BRAINSTORM_REV=69bbf5335fd967d89de90428fb22a1855526ce14
MICROSTATE_REV=a46ddd9459d2e2f8a2a7064841dcacb45766b329
CVIK_REV=22382ec1dd8e12025868a0b00d9e9a3a99fe6b4c
BCT_URL="https://drive.google.com/uc?export=download&id=1DmMvRnferBfGe057O-sZwB5jL4j8w1Hu"   # BCT.zip, 2019-03-03
BST_JAR_URL="https://github.com/brainstorm-tools/bst-java/raw/e931f549b863eff9f3fdfcdd23b76ae7ab790cdc/brainstorm/dist/brainstorm.jar"
BST_JAR_SHA256=a96e96b3c371afb546a9096eeeb39271c13a712b34cde1d40d7a007125f54b0c   # the validated copy's (zip of 3.250107) = bst-java e931f54

run() {
  if [ "$DRY" = 1 ]; then printf '  %s\n' "$*"; else "$@"; fi
}

fail() {   # message, folder to remove (a partial download): stop the script
  echo "ERROR: $1" >&2
  if [ -n "${2:-}" ] && [ "$DRY" != 1 ]; then rm -rf "$2"; echo "  (removed $2: run the script again)" >&2; fi
  exit 1
}

fetch_at() {   # url folder commit: that commit only, no history (status 1: the folder exists)
  # explicit checks: set -e does not act inside a function called with ||
  local url="$1" dir="$2" rev="$3"
  if [ -d "$DEST/$dir" ]; then
    if [ "$DRY" != 1 ] && [ -z "$(ls -A "$DEST/$dir" | grep -v '^\.git$' || true)" ]; then
      fail "$DEST/$dir exists but holds no files (an earlier download failed?): delete it and run again"
    fi
    echo "$DEST/$dir exists: left as it is"
    return 1
  fi
  echo "== $dir ($rev)"
  run git init --quiet "$DEST/$dir" || fail "git init $DEST/$dir" "$DEST/$dir"
  run git -C "$DEST/$dir" config core.autocrlf false || fail "git config in $DEST/$dir" "$DEST/$dir"   # the files' own bytes (Windows: no CRLF, same fingerprints)
  run git -C "$DEST/$dir" remote add origin "$url" || fail "git remote add in $DEST/$dir" "$DEST/$dir"
  run git -C "$DEST/$dir" fetch --quiet --depth 1 origin "$rev" || fail "could not fetch $url at $rev" "$DEST/$dir"
  run git -C "$DEST/$dir" -c advice.detachedHead=false checkout --quiet FETCH_HEAD || \
    fail "could not check out $rev in $DEST/$dir" "$DEST/$dir"
}

if [ "$DRY" != 1 ]; then
  mkdir -p "$DEST"
  DEST="$(cd "$DEST" && pwd)"      # absolute: the folders below do not depend on where the script runs
fi
echo "Toolboxes into $DEST"

fetch_at https://github.com/fieldtrip/fieldtrip.git fieldtrip-toolbox "$FIELDTRIP_REV" || true
if fetch_at https://github.com/brainstorm-tools/brainstorm3.git brainstorm3 "$BRAINSTORM_REV"; then
  # the zip of this version ends doc/version.txt with its commit (no final newline)
  if [ "$DRY" = 1 ]; then
    printf '  %s\n' "append '% github $BRAINSTORM_REV' to $DEST/brainstorm3/doc/version.txt"
  else
    printf '\n%% github %s' "$BRAINSTORM_REV" >> "$DEST/brainstorm3/doc/version.txt"
  fi
  # Brainstorm's fix of the GIfTI reader for Java 9+ (commit 952475b), on this version
  PATCH="$HERE/brainstorm_base64_952475b.patch"
  if [ "$DRY" = 1 ]; then
    printf '  %s\n' "patch -d $DEST/brainstorm3 -p1 --binary --forward < $PATCH"
  else
    patch -d "$DEST/brainstorm3" -p1 --binary --forward --quiet < "$PATCH" || \
      fail "the patch $PATCH did not apply to Brainstorm" "$DEST/brainstorm3"
  fi
  # java/brainstorm.jar: in the zip, not in git (Brainstorm downloads it at its first start)
  JAR="$DEST/brainstorm3/java/brainstorm.jar"
  run mkdir -p "$DEST/brainstorm3/java"
  # to a temporary name first: an interrupted download leaves no partial jar
  if run curl -fsSL -o "$JAR.part" "$BST_JAR_URL" && run mv "$JAR.part" "$JAR"; then
    if [ "$DRY" != 1 ]; then
      if command -v shasum > /dev/null; then SUM="$(shasum -a 256 "$JAR")"; else SUM="$(sha256sum "$JAR")"; fi
      if [ "${SUM%% *}" != "$BST_JAR_SHA256" ]; then
        echo "WARNING: $JAR (bst-java e931f54) differs from the validated jar (SHA-256 $BST_JAR_SHA256;"
        echo "  a web page instead of the jar if it is small): Brainstorm's interface and database code;"
        echo "  the pipeline's filter and scout functions do not use it"
      fi
    fi
  else
    rm -f "$JAR.part"
    echo "WARNING: $BST_JAR_URL could not be downloaded: Brainstorm will download its jar at its first start"
    echo "  (needed only by the Brainstorm tests and tools/compare_with_brainstorm.m)"
  fi
elif [ "$DRY" != 1 ] && [ ! -f "$DEST/brainstorm3/toolbox/misc/bst_base64.m" ]; then
  echo "WARNING: $DEST/brainstorm3 lacks Brainstorm's GIfTI fix (toolbox/misc/bst_base64.m, $HERE/brainstorm_base64_952475b.patch):"
  echo "  tools/make_anatomy.m cannot read CAT12's surfaces; delete the folder and run this script again"
fi
fetch_at https://github.com/corcorana/restingIAF.git restingIAF b25db386c3fbbc9a40394b56cf94aaa7ad5824cc || true

if [ "$STATIC" = 1 ]; then          # static only: no clustering, no state graph metrics
  echo
  echo "Then check the versions in MATLAB (setup_toolboxes, see the header of this script)."
  exit 0
fi

if [ ! -f "$DEST/modkmeans/modkmeans.m" ]; then
  echo "== modkmeans (modkmeans.m, calc_fitmeas.m of the Microstate EEGlab toolbox, folder MST1.0)"
  TMP="$(mktemp -d)"
  DEST_SAVED="$DEST"; DEST="$TMP"
  fetch_at https://github.com/atpoulsen/Microstate-EEGlab-toolbox.git ms "$MICROSTATE_REV" || true
  DEST="$DEST_SAVED"
  made=""                                       # removed on failure only if made here
  [ -d "$DEST/modkmeans" ] || made="$DEST/modkmeans"
  run mkdir -p "$DEST/modkmeans"
  if ! run cp "$TMP/ms/MST1.0/modkmeans.m" "$TMP/ms/MST1.0/calc_fitmeas.m" "$DEST/modkmeans/"; then
    rm -rf "$TMP"
    fail "modkmeans.m or calc_fitmeas.m not found in the Microstate EEGlab toolbox at $MICROSTATE_REV" "$made"
  fi
  rm -rf "$TMP"
fi

run mkdir -p "$DEST/GitHub resources"
fetch_at https://github.com/adanjoga/cvik-toolbox.git "GitHub resources/cvik-toolbox-master" "$CVIK_REV" || true

if [ ! -d "$DEST/BCT/2019_03_03_BCT" ]; then
  echo "== BCT (release 2019-03-03, the zip linked from https://sites.google.com/site/bctnet/)"
  TMP="$(mktemp -d)"
  if run curl -fsSL -o "$TMP/BCT.zip" "$BCT_URL" && run unzip -q "$TMP/BCT.zip" -d "$TMP/bct"; then
    run mkdir -p "$DEST/BCT"
    if ! run mv "$TMP/bct/2019_03_03_BCT" "$DEST/BCT/"; then
      rm -rf "$TMP"
      fail "the BCT zip does not hold the folder 2019_03_03_BCT, or it could not be moved into $DEST/BCT"
    fi
  else
    rm -rf "$TMP"
    fail "BCT could not be downloaded (or the download is not the zip): get BCT.zip (2019-03-03) from https://sites.google.com/site/bctnet/ and unzip it into $DEST/BCT"
  fi
  rm -rf "$TMP"
fi

echo
echo "Then check the versions in MATLAB (setup_toolboxes, see the header of this script)."
