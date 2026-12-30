Walnut 8.0-alpha (commit in WALNUT_COMMIT), built with ./build.sh, run as ./walnut.sh from the Walnut directory
with these files copied to "Command Files/".
- book.txt: predicates gd (digit 1 at the position of 3^{l-1}), idd/itt/ihh (membership in I^D, I^T, I^H), gg/dd/tt/hh (both in the same level).
- t1.txt, t4.txt: sanity checks of the encodings (t4 output compared with Python in ../scheme.py ranges 0..40: 0 mismatches).
- t2.txt: Lemma book, statements c00..c22 (all TRUE).
- t3.txt: control: dropping the G-only disjunct makes c11 FALSE.
- t5.txt: the recursions of Theorem zeros (D and G tables, and T <-> G shift), all TRUE.
