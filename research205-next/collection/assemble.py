"""Rebuild the anthology from the 19 separate PDFs. Requires Python 3.10+, pypdf 6, XeLaTeX."""
from __future__ import annotations
import csv
import os
import subprocess
import sys
from pathlib import Path
from pypdf import PdfReader, PdfWriter
from pypdf.generic import DictionaryObject, NameObject, ArrayObject, DecodedStreamObject, Fit, NullObject
from pypdf.annotations import Link

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else ROOT/"research205-next/build/volume"
OUT.mkdir(parents=True,exist_ok=True)
PART = Path(sys.argv[2]).resolve() if len(sys.argv)>2 else ROOT/"output/pdf"
rows = list(csv.DictReader((HERE/"catalog.tsv").open(encoding="utf8"),delimiter="\t"))
groups={1:"一　反例指数与多次检查",8:"二　连续指数、字型和乘法窗口",11:"三　文法与自动机的归纳边界",15:"四　三进整除、压缩与余数覆盖"}
lines=[]
p=5
for i,d in enumerate(rows,1):
    assert int(d['id'])==i
    d["start"]=p
    if i in groups:lines.append(r"\smallhead{"+groups[i]+"}")
    p+=int(d['pages'])
    d['end']=p-1
    name=d['title'].replace("投影独立方向","投影、独立方向")
    lines.append(r"\rowentry{%02d}{%d}{%d}{%s}"%(i,d['start'],d['end'],name))
assert p==140
lines.append(r"\rowentry{附}{140}{140}{两个方向的分支条件不能保证交集}")
(OUT/"contents-list.tex").write_text('\n'.join(lines)+'\n',encoding="utf8")
env=dict(os.environ)
env["TEXINPUTS"]=str(OUT)+os.pathsep+env.get("TEXINPUTS","")
for turn in range(2):
    with (OUT/"compile_guide.log").open('wb') as f:
        subprocess.run(["xelatex","-no-shell-escape","-halt-on-error","-interaction=nonstopmode",
                        "-output-directory="+str(OUT),"guide.tex"],check=True,cwd=HERE,
                       stdout=f,stderr=subprocess.STDOUT,env=env)
guide=PdfReader(OUT/'guide.pdf')
assert len(guide.pages)==5, "guide should be four pages plus the supplement"
parts=[]
for d in rows:
    src=PART/("205-"+d['title']+".pdf")
    if not src.exists():src=PART/d['file']/(d['file']+".pdf")
    a=PdfReader(src)
    assert len(a.pages)==int(d['pages'])
    parts.append(a)

book=PdfWriter()
book.add_metadata({"/Title":"三的幂与二进制禁串 111 · 205 问题研究续编",
                   "/Author":"205 问题研究笔记","/Subject":"2026 年 12 月 25 日阶段归档"})
book.page_mode="/UseOutlines"
font=DictionaryObject({NameObject("/Type"):NameObject("/Font"),NameObject("/Subtype"):NameObject("/Type1"),
                       NameObject("/BaseFont"):NameObject("/Helvetica")})
fref=book._add_object(font)
pending=[]
def fitpos(x):
    def val(a):
        v=x.get(a)
        return None if v is None or isinstance(v,NullObject) else float(v)
    return Fit.xyz(val('/Left'),val('/Top'),val('/Zoom')) if x.get('/Type')=='/XYZ' else Fit.fit()
def addpages(a,nums,base):
    dests=a.named_destinations
    for j in nums:
        orig=a.pages[j]
        # Rebuild each article's links below, isolating its named destinations.
        saved=orig.pop('/Annots',None)
        try:
            new=book.add_page(orig)
        finally:
            if saved is not None:
                orig[NameObject('/Annots')]=saved
        ip=len(book.pages)-1
        for ref in (orig.get('/Annots') or []):
            info=ref.get_object()
            assert info.get('/Subtype')=='/Link'
            rect=tuple(map(float,info['/Rect']))
            action=info['/A']
            if action['/S']=='/GoTo':
                dst=dests[str(action['/D'])]
                pending.append((ip,rect,base+a.get_destination_page_number(dst),fitpos(dst)))
            elif action['/S']=='/URI':
                key=str(action['/URI'])
                if key.startswith("vol:"):
                    pending.append((ip,rect,int(key[4:])-1,Fit.fit()))
                else:
                    assert key.startswith(('http://','https://'))
                    pending.append((ip,rect,key,None))
            else:
                raise ValueError(str(action))
        if ip:
            resources=new['/Resources']
            fonts=resources['/Font']
            fonts[NameObject('/VolFont')]=fref
            extra=DecodedStreamObject()
            extra.set_data((f"q 0.22 0.39 0.44 rg BT /VolFont 9 Tf 1 0 0 1 277 36 Tm "
                            f"({ip+1:03d}  /  140) Tj ET Q\n").encode('ascii'))
            old=new.raw_get('/Contents')
            cont=ArrayObject(old) if isinstance(old,ArrayObject) else ArrayObject([old])
            cont.append(book._add_object(extra))
            new[NameObject('/Contents')]=cont
            if ip!=1:
                pending.append((ip,(266,30,332,50),1,Fit.fit()))
addpages(guide,range(4),0)
for d,a in zip(rows,parts):
    assert len(book.pages)==d['start']-1
    addpages(a,range(len(a.pages)),d["start"]-1)
addpages(guide,[4],135)
assert len(book.pages)==140
for src,rect,dst,fit in pending:
    if isinstance(dst,int):
        assert 0<=dst<140
        note=Link(rect=rect,target_page_index=dst,fit=fit,border=[0,0,0])
    else:
        note=Link(rect=rect,url=dst,border=[0,0,0])
    written = book.add_annotation(page_number=src,annotation=note)
    if isinstance(dst,int):
        # Local /Dest arrays must reference a page object, not a zero-based number.
        written['/Dest'][0] = book.pages[dst].indirect_reference
def subheadings(a,items,root,base):
    child=None
    for ent in items:
        if isinstance(ent,list):
            assert child is not None
            subheadings(a,ent,child,base)
        else:
            i=a.get_destination_page_number(ent)
            assert 0<=i<len(a.pages)
            child=book.add_outline_item(str(ent['/Title']),base+i,parent=root,fit=fitpos(ent),is_open=False)
intro=book.add_outline_item("阶段导读",0,bold=True,color="#00675B")
for n,t in enumerate(("分篇目录","主要结论","证明方法的边界"),1):
    book.add_outline_item(t,n,parent=intro)
for i,(d,a) in enumerate(zip(rows,parts),1):
    base=d["start"]-1
    if i in groups:
        parent=book.add_outline_item(groups[i],base,bold=True,color="#00675B")
    t=f"{i:02d}  "+d['title'].replace("投影独立方向","投影、独立方向")
    sec=book.add_outline_item(t,base,parent=parent,is_open=False)
    subheadings(a,a.outline,sec,base)
book.add_outline_item("补记　两个方向的分支条件不能保证交集",139,bold=True,color="#00675B")
with (OUT/"205-二进制禁串续研合订本.pdf").open("wb") as f:
    book.write(f)
print("OK",len(book.pages),"pages",len(pending),"links")
