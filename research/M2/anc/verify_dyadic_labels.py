"""Enumerate the anchors, triangles and exact group-label classes."""
from collections import Counter
from fractions import Fraction
from itertools import product
import json


def inverse(word):
    return word.swapcase()[::-1]


def commutator(x, y):
    return x + y + inverse(x) + inverse(y)


def act(word, x):
    for letter in reversed(word):
        generator = letter.lower()
        direction = 1 if letter.islower() else -1
        if generator == "u":
            x = 2*x if direction == 1 else x/2
        elif x.denominator == 1:
            if generator == "t":
                x += direction
            elif generator == "s" and x % 2 == 0:
                x += 2*direction
            elif generator == "v" and x % 2 == 1:
                x += 2*direction
    return x


IDENTITY = (0, 1, 2)
SWAPS = {"a": (1, 0, 2), "b": (0, 2, 1)}


def key(word):
    word = word.replace("j", "ab").replace("J", "BA")
    lamps = {}
    for i, letter in enumerate(word):
        if letter.lower() in SWAPS:
            site = act(word[:i], Fraction(0))
            old = lamps.get(site, IDENTITY)
            lamps[site] = tuple(old[j] for j in SWAPS[letter.lower()])
    exponent = 0
    for letter in reversed(word):
        exponent += (letter == "u") - (letter == "U")
        assert -1 <= exponent <= 1
    action = tuple(act(word, Fraction(x, 2)) for x in range(8))
    pattern = tuple(sorted((site, value) for site, value in lamps.items() if value != IDENTITY))
    return exponent, action, pattern


def audit():
    gens = "abustvj"
    words = ["aa", "bb", "ababab", "SutU", "VtsT", "ttVS", commutator("s","v"), "Jab"]
    for x in "ab":
        words.extend((commutator("u", x), commutator("v", x),
                      commutator("s", "t"+x+"T")))
    words.extend(commutator(x, "t"+y+"T") for x,y in product("ab", repeat=2))
    assert len(words) == 18 and sum(map(len,words)) == 93
    assert all(key(w)==key("") for w in words)
    anchors = [""] + list(gens + gens.upper())
    triangles = [(g,g.upper(),"") for g in gens]
    for word in words:
        anchors += [word[:i] for i in range(2,len(word))]
        triangles += [
            (word[:i], word[i], word[:i+1] if i+1 < len(word) else "")
            for i in range(1,len(word))
        ]
    assert all(key(x+y)==key(z) for x,y,z in triangles)
    classes = Counter(key(w) for w in anchors + [
        w for x,y,_ in triangles for w in ("",y,x,x+y)
    ])
    report = {
        "anchors": len(anchors), "triangles":len(triangles),
        "system_dimension":len(anchors)+2*len(triangles),
        "occupied_slots":sum(classes.values()),
        "class_count":len(classes), "ones_in_ordered_gram":sum(s*s for s in classes.values())
    }
    assert report == {"anchors":72,"triangles":82,"system_dimension":236,
                      "occupied_slots":400,"class_count":40,"ones_in_ordered_gram":16638}
    return report


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
