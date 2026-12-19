"""Domain maxima of chosen dump fields, owned cells: maxima.py <dump dirs>"""
import sys
src=open(__file__.replace("maxima.py","cmpdump.py")).read().replace("sys.exit(main())",""); argv, sys.argv = sys.argv, sys.argv[:1]; exec(src); sys.argv = argv
for r in sys.argv[1:]:
    for s in steps(r):
        o={}
        for n in ("qa_qv","qa_qc","qa_qr","qa_ncr","qa_qi","qa_qs","qa_qg","rain","wa"):
            if n in names(r,s): a=globalise(r,s,n); o[n]=f"{a.max():.3g}"; 
            if n in ("qa_qc","qa_qr","qa_qi","qa_qs","qa_qg","rain"): o[n]+=f" ({int((a>0).sum())} cells >0)"
        print(r,"step",s,o)
