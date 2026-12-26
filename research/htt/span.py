import collections,json,re,sys
# Count full CAG tracts between exact HTT anchors; at most one vote per template.
left='AAGTCCTTC';right='CAACAGCCG'
by=collections.defaultdict(set);counts=collections.Counter();errors=0;lengths=collections.Counter()
for row in sys.stdin:
 r=row.rstrip().split('\t')
 seq=r[9];lengths[len(seq)]+=1
 m=re.search(left+'((?:CAG)+)'+right,seq)
 if not m:continue
 q=r[10][m.start():m.end()]
 if not q or min(map(ord,q))<43:errors+=1;continue
 n=len(m.group(1))//3
 counts[n]+=1;by[r[0]].add(n)
print(json.dumps(dict(read_lengths=lengths,reads=counts,templates=collections.Counter(next(iter(z)) for z in by.values() if len(z)==1),conflict=sum(len(z)>1 for z in by.values()),lowq=errors)))
