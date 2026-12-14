from universal_verify import BASE,gzip,json,name,coeffs,check_one
for k in (6,7):
 for case,total in [('cyc',{6:205,7:9568}[k]),('trans',{6:139,7:5668}[k])]:
  with gzip.open(BASE/('support_'+case+str(k)+'.json.gz'),'rt') as f:data,un=json.load(f)
  assert un==[] and len(data)==total
  M=coeffs(case);seen=set()
  for raw,ys in data:
   shape=tuple(map(tuple,raw))
   assert name(shape)==shape and shape not in seen
   seen.add(shape)
   check_one(shape,ys,M)
  print(case,k,len(seen),'fixed positive definite negative-score witnesses',flush=True)
