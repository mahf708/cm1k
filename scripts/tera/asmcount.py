import re,sys
s=open(sys.argv[1]).read()
for f in re.split(r'\n\.Lfunc_end\d+:',s):
    m=list(re.finditer(r'^(_Z\w+):',f,re.M))
    if not m: continue
    n=m[-1][1]; b=f[m[-1].end():]
    if 'weep' not in n and 'Sound' not in n: continue
    i=re.search(r'sweepsILi(\d+)E',n); u=re.search(r'E(UliiE\d*_?|\w{0,0})',n)
    print((i and i[1]), 'up' if 'UliiE_' in n else 'down' if 'UliiE0_' in n else n[-60:], 'lines',b.count('\n'),'stack',len(re.findall(r'\b(?:buffer|scratch)_(?:load|store)',b)),'mem',len(re.findall(r'\b(?:flat|global)_(?:load|store)',b)))
