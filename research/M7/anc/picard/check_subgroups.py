from c6_sat import scan,D
import json
for mode in ('res','whole','full'):
 generated=scan(mode)
 assert json.loads(json.dumps(generated))==json.loads((D/f'c6_sat_{mode}.json').read_bytes())
print('All three generated subgroup tables agree entry by entry.')
