"""Regenerate the generated tables of the OSET user's manual from the code.

    python3 docs/user-manual/generate_tables.py [ROOT]

ROOT is the root of the repository (default: ../.. from this file). It rewrites the rows of
the function index (chapters/function-index.tex: every public MATLAB and Python function, its
folder, the first line of its MATLAB help, or the description of the folder README, and its
languages) and of the renamed functions (chapters/migration.tex, from deprecations.csv). Only
the rows between \\endlastfoot and \\end{xltabular} are replaced.
"""

import ast
import csv
import glob
import os
import re
import sys
import unicodedata
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))


def index_rows(R):
    def ascii_tex(s):
        s=s.replace('\u2013','--').replace('\u2014','---').replace('\u2019',"'").replace('\u2018',"`").replace('\u201c',"``").replace('\u201d',"''")
        s=s.replace('\u00b5','\\textmu{}').replace('\u03bc','\\textmu{}').replace('\u00d7','$\\times$').replace('\u2264','$\\le$').replace('\u2265','$\\ge$').replace('\u00b1','$\\pm$').replace('\u2192','$\\to$').replace('\u00b0','\\textdegree{}').replace('\u221a','$\\sqrt{}$').replace('\u2212','$-$')
        s=unicodedata.normalize('NFKD',s).encode('ascii','ignore').decode()
        return s
    def esc(s):
        out=[];parts=re.split(r'(`[^`]*`)',s)
        for p in parts:
            code=p.startswith('`') and p.endswith('`') and len(p)>1
            if code: p=p[1:-1]
            p=re.sub(r'\[([^\]]*)\]\([^)]*\)',r'\1',p)
            q=p.replace('\\','\\textbackslash{}').replace('&','\\&').replace('%','\\%').replace('#','\\#').replace('_','\\_').replace('$','\\$').replace('{','\\{').replace('}','\\}').replace('^','\\^{}').replace('~','\\textasciitilde{}').replace('<','\\textless{}').replace('>','\\textgreater{}')
            q=q.replace('\\textbackslash\\{\\}','\\textbackslash{}')
            out.append(f'\\code{{{q}}}' if code else q)
        return ascii_tex(''.join(out))
    rows={}
    def parse(path, lang_side):
        rel=os.path.relpath(os.path.dirname(path),R)
        dom=rel.replace('matlab/tools/','').replace('python/src/oset/','').replace('python/src/oset','')
        for line in Path(path).read_text(encoding='utf-8').splitlines():
            cells=[c.strip() for c in line.strip().strip('|').split('|')]
            if len(cells)<6 or not cells[0].startswith('`'): continue
            name=cells[0].strip('`')
            ml=cells[2]; py=cells[3]
            has_ml = bool(ml) and ml not in ('-','\u2014','') 
            has_py = bool(py) and py not in ('-','\u2014','')
            r=rows.setdefault(name,{'dom':dom,'desc':cells[1],'ml':False,'py':False})
            r['ml']|=has_ml; r['py']|=has_py
            if not r['desc']: r['desc']=cells[1]
    for p in glob.glob(R+'/matlab/tools/**/README.md',recursive=True):
        if '/deprecated' in p: continue
        parse(p,'m')
    for p in glob.glob(R+'/python/src/oset/**/README.md',recursive=True):
        if '/_' in p or '/data/' in p: continue
        parse(p,'p')
    # verify against code
    ml={os.path.basename(f)[:-2] for f in glob.glob(R+'/matlab/tools/**/*.m',recursive=True) if '/deprecated/' not in os.path.relpath(f,R) and '/private/' not in os.path.relpath(f,R)}
    py=set()
    for f in glob.glob(R+'/python/src/oset/**/*.py',recursive=True):
        if any(part.startswith('_') and part!='__init__.py' for part in os.path.relpath(f,R+'/python/src/oset').split(os.sep)): continue
        t=ast.parse(Path(f).read_text(encoding='utf-8'))
        for n in t.body:
            if isinstance(n,(ast.FunctionDef,ast.ClassDef)) and not n.name.startswith('_'): py.add(n.name)
    for n,r in rows.items():
        r['ml']= n in ml; r['py']= n in py or (r['py'] and n in py)
    miss_ml=sorted(ml-set(rows)); sorted(n for n in py-set(rows) if True)
    # drop rows not in code at all
    rows={n:r for n,r in rows.items() if r['ml'] or r['py']}
    for n in miss_ml:
        rows[n]={'dom':'?','desc':'','ml':True,'py':n in py}   # description: the MATLAB help (h1 below)
    def h1(name):
        fs=[f for f in glob.glob(R+f'/matlab/tools/**/{name}.m',recursive=True) if '/deprecated/' not in os.path.relpath(f,R) and '/private/' not in os.path.relpath(f,R)]
        if not fs: return None
        L=Path(fs[0]).read_text(encoding='utf-8',errors='replace').split('\n')
        i=0
        while i<len(L) and not re.match(r'^\s*%\s*'+re.escape(name)+r'\s*-',L[i]):
            i+=1
            if i>15: return None
        if i>=len(L): return None
        txt=re.sub(r'^\s*%\s*'+re.escape(name)+r'\s*-\s*','',L[i]); i+=1
        while i<len(L) and re.match(r'^\s*%\s{2,}\S',L[i]) and not re.match(r'^\s*%\s*(Syntax|Usage|Inputs)',L[i]):
            txt+=' '+L[i].strip().lstrip('%').strip(); i+=1
        return txt.strip()
    for n,r in rows.items():
        t=h1(n)
        if t: r['desc']=t
        r['desc']=re.split(r'(?<!e\.g)(?<!i\.e)(?<!\bvs)(?<!et al)(?<!\b[A-Z])\.\s+(?=[A-Z])',r['desc'].strip())[0]
        fs=[f for f in glob.glob(R+f'/matlab/tools/**/{n}.m',recursive=True) if '/deprecated/' not in os.path.relpath(f,R) and '/private/' not in os.path.relpath(f,R)]
        if fs: r['dom']=os.path.relpath(os.path.dirname(fs[0]),R+'/matlab/tools')
        else:
            pf=glob.glob(R+f'/python/src/oset/**/{n}.py',recursive=True)
            if pf: r['dom']=os.path.relpath(os.path.dirname(pf[0]),R+'/python/src/oset')
    lines=[]
    lines.append("% Generated from the folder READMEs of matlab/tools and python/src/oset, checked against the code; do not edit by hand.")
    for dom in sorted({r['dom'] for r in rows.values()}):
        pass
    for n in sorted(rows, key=lambda k:(rows[k]['dom'],k.lower())):
        r=rows[n]
        d=esc(r['desc']).rstrip('.')
        lines.append('\\code{{{}}} & {} & {} & {} & {} \\\\'.format(n.replace('_','\\_'), r['dom'].replace('_','\\_').replace('/','/\\allowbreak '), d, '\\avail' if r['ml'] else '\\navail', '\\avail' if r['py'] else '\\navail'))
    return lines[1:]



def migration_rows(R):
    with open(R+'/deprecations.csv',encoding='utf-8',newline='') as f:
        rows=list(csv.DictReader(f))
    def esc(s):
        s=s.replace('\\','\\textbackslash{}').replace('&','\\&').replace('%','\\%').replace('#','\\#').replace('_','\\_').replace('$','\\$').replace('{','\\{').replace('}','\\}').replace('~','\\textasciitilde{}')
        return s.encode('ascii','ignore').decode()
    def clean(n):
        n=re.sub(r'\s*\((?:2026, )?matlab_issues item \d+\)','',n)
        n=re.sub(r';\s*open issues [\d/]+','',n)
        n=re.sub(r';\s*previous implementation archived in [^;]*','',n)
        n=re.sub(r'\s*\(ecg-diagnosis[^)]*\)','',n)
        n=n.replace('renamed 2026 (purpose-based names)','renamed (purpose-based names)')
        n=n.replace('maintainer 2026-12-22','')
        return n.strip().rstrip(';').strip()
    out=[]
    for r in sorted(rows,key=lambda r:r['old_name'].lower()):
        new=r['new_name'].strip()
        note=clean(r['notes'] or '')
        dec=clean(r['decision'] or '')
        if not new and dec: note=(note+'; ' if note else '')+dec
        note=re.sub(r'\(\s*\)','',note)
        old=esc(r['old_name'])
        if len(r['old_name']) > 20:   # a long CamelCase name may break between its words
            old=re.sub(r'(?<=[a-z0-9])(?=[A-Z])', r'\\allowbreak{}', old)
        out.append('\\code{{{}}} & {} & {} \\\\'.format(old, f'\\code{{{esc(new)}}}' if new else '--', esc(note)))
    return out



def replace_rows(path, rows):
    text = Path(path).read_text(encoding="ascii")
    a = text.index("\\endlastfoot\n") + len("\\endlastfoot\n")
    b = text.index("\\end{xltabular}")
    Path(path).write_text(text[:a] + "\n".join(rows) + "\n" + text[b:], encoding="ascii")


def main():
    root = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", ".."))
    if not os.path.isdir(os.path.join(root, "matlab", "tools")) and os.path.isdir(os.path.join(root, "public")):
        root = os.path.join(root, "public")
    replace_rows(os.path.join(HERE, "chapters", "function-index.tex"), index_rows(root))
    replace_rows(os.path.join(HERE, "chapters", "migration.tex"), migration_rows(root))


if __name__ == "__main__":
    main()
