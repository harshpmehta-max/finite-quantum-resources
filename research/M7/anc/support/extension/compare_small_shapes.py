from universal_verify import compare_all,BASE,gzip,json
for k in [6,7]:
  got=compare_all(k)
  for case in ['cyc','trans']:
    with gzip.open(BASE/('support_'+case+str(k)+'.json.gz'),'rt') as f: data,un=json.load(f)
    assert not un
    expected={tuple(tuple(x) for x in shape) for shape,ys in data}
    assert got[case]==expected and len(data)==len(expected)
    print(k,case,len(expected),'direct full-subset keys exactly equal fixed input keys',flush=True)
