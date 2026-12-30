#!/bin/bash
# archive_round.sh <round_dir> [keep]
# Archive reference files of a finished round to the NAS. Always keep local files.
set -u
dir=${1:?round dir}
mode=${2:-keep}
case "$mode" in keep|delete|slim) ;; *) echo "bad mode $mode (keep|delete|slim)" >&2; exit 2;; esac
# a finished normal round is never removed entirely: "delete" means slim for it (only *_failed_*/*_hung_* dirs are deleted after archiving)
case "$(basename "$1")" in *_failed_*|*_hung_*) ;; *) [ "$mode" = delete ] && mode=slim;; esac
NAS=/mnt/nas/AdminHome/Shallit9
name=$(basename "$dir"); name=${name#s9codex_}
[ -d "$dir" ] || { echo "no such dir $dir"; exit 1; }
# refuse if any process has its cwd under the dir (round still running)
for p in /proc/[0-9]*; do c=$(readlink "$p/cwd" 2>/dev/null); case "$c" in "$dir"|"$dir"/*) echo "busy: pid ${p#/proc/} cwd $c"; exit 2;; esac; done
mkdir -p "$NAS/$name" || exit 3
lst=$(mktemp /tmp/arch_list.XXXXXX)
cd "$dir" || exit 1
find . \( -name __pycache__ -o -name .git -o -name node_modules \) -prune -o -type f \
  \( \( \( -iname '*.md' -o -iname '*.txt' -o -iname '*.tsv' -o -iname '*.csv' -o -iname '*.json' -o -iname '*.py' -o -iname '*.c' -o -iname '*.cpp' -o -iname '*.h' -o -iname '*.sh' -o -iname '*.log' -o -iname 'SHA256SUMS' \) -size -20M \) \
  -o \( -size -2M ! -iname '*.bin' ! -iname '*.u16' ! -iname '*.i16' ! -iname '*.o' ! -iname '*.so' ! -iname '*.a' ! -iname '*.pyc' ! -iname '*.npy' \) \) -print > "$lst"
n=$(wc -l < "$lst")
tarf="$NAS/$name/$name.tar.zst"
tmp="$tarf.part"
sha_w=$( (tar -cf - -T "$lst" 2>/dev/null | zstd -q -T4 -3 | tee "$tmp" | sha256sum | cut -d' ' -f1) )
sync -- "$tmp" || { echo "cannot sync $tmp" >&2; exit 4; }
sha_r=$(sha256sum "$tmp" | cut -d' ' -f1)
cnt=$(zstd -dc "$tmp" | tar -tf - | grep -vc '/$')
if [ "$sha_w" != "$sha_r" ] || [ "$cnt" -ne "$n" ]; then echo "VERIFY FAILED $name: sha $sha_w vs $sha_r, files $cnt vs $n"; rm -f "$tmp"; rm -f "$lst"; exit 4; fi
mv "$tmp" "$tarf"
# plain copies of the key text files for browsing
for f in REPORT.md PROOFS.md PROOF_ATTEMPT.md PREDICTIONS.md NEXT_GOAL.md REPRODUCE.md ERRORS.md ERRORS.txt SHA256SUMS; do [ -f "$f" ] && cp -p "$f" "$NAS/$name/$f"; done
sz=$(stat -c %s "$tarf"); tot=$(du -sb "$dir" | cut -f1)
printf '%s\t%s files\t%s B archive\t%s B local before\t%s\tsha256 %s\n' "$name" "$n" "$sz" "$tot" "$(date -Is)" "$sha_r" >> "$NAS/INDEX.tsv"
rm -f "$lst"
cd /
case "$mode" in
  delete) rm -rf -- "$dir"; echo "archived $name ($n files, $sz B), local dir deleted";;
  slim)   # keep only the small essentials locally, everything else is in the verified NAS archive
          find "$dir" -mindepth 1 \( -type f -o -type l \) ! -name REPORT.md ! -name ROUTE.md ! -name STATE_OF_PROOF.md ! -name PROOFS.md ! -name PROOF_ATTEMPT.md ! -name SHA256SUMS ! -name rc.txt ! -name FINAL_RESULT.md ! -name NEED_HUMAN.md ! -name SOLVED_BY_OTHERS.md -delete
          find "$dir" -mindepth 1 -depth -type d -empty -delete
          echo "archived $name ($n files, $sz B), local slimmed";;
  *)      echo "archived $name ($n files, $sz B), local kept";;
esac
