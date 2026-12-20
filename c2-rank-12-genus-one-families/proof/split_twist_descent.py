import json,re,sympy as S
from pathlib import Path
here=Path(__file__).resolve().parent
src=(here/'support_descent.py').read_text(encoding='utf-8-sig');t=S.Symbol('t')
results=[]
for row in json.load(open('split_twist_witnesses.json')):
 q=S.sympify(row['q']);print('ALTERNATE',q,flush=True)
 script=re.sub(r'^q2=.*$', 'q2='+str(q),src,flags=re.M)
 script=re.sub(r'^assert all\(pow\(int\(S.discriminant.*$', '',script,flags=re.M)
 script=script[:script.index("json.dump({'primes':records")]
 ns={'__file__':str(here/'support_descent.py')};exec(compile(script,'support_descent.py','exec'),ns)
 r=ns['alives'];results.append({'q':str(q),'ranks_upper':{k:(len(v[0]).bit_length()-1)+(len(v[1]).bit_length()-1)-2 for k,v in r.items()},'masks':r,'primes':ns['records']})
 print('UPPER',results[-1]['ranks_upper'],flush=True)
json.dump(results,open('split_twist_descent.json','w'),indent=2)
