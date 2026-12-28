#!/usr/bin/env python3
"""
Writes a Badread error model where every error is chosen with fixed proportions of
substitutions, insertions and deletions, the same in every sequence context.

    make_error_model.py <sub> <ins> <del> > model

The three values are relative weights: 2 1 1 gives 50% substitutions, 25% insertions and
25% deletions. How many errors there are is decided by Badread's --identity, not by the model.

Badread changes a read by picking a random 3-mer and replacing it with one of the alternatives
listed for it in the model. Each alternative here changes only the middle base:
  substitution  ACG -> AAG, AGG, ATG       (each sub/3)
  deletion      ACG -> AG                  (del)
  insertion     ACG -> ACAG, ACCG, ...     (each ins/4: a random base after the middle one)
The first entry of a line must be the unchanged 3-mer. Its probability does not matter, because
Badread skips the draws that change nothing, so it is set to 0 except for a tiny excess that
makes every line add up to more than 1: Badread adds a "random change" option to a line whose
probabilities add up to less than 1, and that would change the proportions.
"""

import itertools
import sys


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    try:
        weights = [float(x) for x in sys.argv[1:]]
    except ValueError:
        sys.exit("sub, ins and del must be numbers")
    if any(w < 0 for w in weights) or sum(weights) == 0:
        sys.exit("sub, ins and del can't be negative, and at least one must be positive")

    sub, ins, dele = (w / sum(weights) for w in weights)
    for kmer in ("".join(x) for x in itertools.product("ACGT", repeat=3)):
        first, middle, last = kmer
        alternatives = []
        if sub > 0:
            alternatives += [(first + b + last, sub / 3) for b in "ACGT" if b != middle]
        if dele > 0:
            alternatives.append((first + last, dele))
        if ins > 0:
            alternatives += [(first + middle + b + last, ins / 4) for b in "ACGT"]
        print(f"{kmer},0.000001;" + "".join(f"{alt},{p:.9f};" for alt, p in alternatives))


if __name__ == "__main__":
    main()
