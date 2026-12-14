from pathlib import Path
import json
from collections import Counter
root = Path(__file__).resolve().parent
required = {}
for tag in ('sweep', 'direct'):
    observations = json.loads((root / ('c6_' + tag + '.json')).read_text())
    base = json.loads((root / ('c6_equal_' + tag + '.json')).read_text())
    later = json.loads((root / ('c6_more_' + tag + '.json')).read_text())
    for row in observations:
        label = row['label']
        coefficients = tuple(tuple(edge) for edge in row['h'])
        assert len(coefficients) == 10
        size = later[label][0] if label in later else base[label]
        assert size == required.setdefault(coefficients, size)
counts = Counter(required.values())
assert counts == {5: 86, 8: 17, 24: 1}
print('104 distinct ordered Gaussian-integer coefficient vectors over 4096:', dict(counts))
