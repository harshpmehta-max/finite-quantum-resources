from pathlib import Path
def read(name):
    rows=[tuple(map(int,l.split())) for l in Path(name).read_text().splitlines()]
    assert len(rows)==len(set(rows))==26000
    assert all(len(r)==7 and r[0]==127 and sum(x.bit_count() for x in r)==32 for r in rows)
    return set(rows)
assert read('generated.txt')==read('atlas32.txt')
a=Path('atlas_recipes.txt').read_text().split('R ')[1:]
uncovered={s.splitlines()[0] for s in a if len(s.splitlines())==1}
b=Path('pair32.txt').read_text().split('R ')[1:]
assert len(b)==len(uncovered)==29 and {s.splitlines()[0] for s in b}==uncovered
assert sum(len(s.splitlines())-1 for s in a)==40273
assert sum(len(s.splitlines())-1 for s in b)==40977
print('Exact equality of all 26000 supports, residual set and palette counts.')
