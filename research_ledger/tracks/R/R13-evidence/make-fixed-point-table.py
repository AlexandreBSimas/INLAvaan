# Convert the independent oracle JSON into the exact fixed-point table.
import json,sys
d=json.load(open(sys.argv[1]))
keys=['q','missing','power','a','b','state','loglik','logprior','fd_gap','prior_delta']
print('\t'.join(keys+['score']))
for r in d['rows']:
    print('\t'.join(str(r[k]) for k in keys)+'\t'+','.join(format(v,'.17g') for v in r['score']))
