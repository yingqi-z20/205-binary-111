"""Check page text, local destinations, URL strings and contents. No network calls."""
import csv
from pathlib import Path
import re
import subprocess
import sys
from pypdf import PdfReader
from pypdf.generic import IndirectObject

if not __debug__:
    raise RuntimeError("Use Python without -O.")
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
PDF=ROOT/'output/pdf'
rows=list(csv.DictReader((HERE/'catalog.tsv').open(encoding='utf8'),delimiter='\t'))
path=Path(sys.argv[1]) if len(sys.argv)>1 else PDF/'205-二进制禁串续研合订本.pdf'
rebuilt=Path(sys.argv[2]) if len(sys.argv)>2 else None

def extract(src):
    text=subprocess.check_output(['pdftotext','-layout',str(src),'-']).decode()
    assert '\ufffd' not in text and '??' not in text, f"Check missing glyphs or references in {src}"
    return text.rstrip('\n\f').split('\f')

book=PdfReader(path)
pages=extract(path)
assert len(book.pages)==len(pages)==140
ids={p.indirect_reference.idnum:i for i,p in enumerate(book.pages,1)}
jumps={}
total=outside=0
for n,page in enumerate(book.pages,1):
    jumps[n]=[]
    for link in page.get('/Annots') or []:
        ref=link.get_object()
        assert ref['/Subtype']=='/Link'
        if '/Dest' in ref:
            obj=ref['/Dest'][0]
            assert isinstance(obj,IndirectObject) and obj.idnum in ids
            jumps[n].append(ids[obj.idnum])
        else:
            assert ref['/A']['/S']=='/URI'
            url=str(ref['/A']['/URI'])
            assert url.startswith(('https://','http://'))
            jumps[n].append(url)
            outside+=1
        total+=1
    if n>=3:
        assert jumps[n][-1]==2, n
    if n>=2:
        seq=re.compile(rf'(?<!\d){n:03d}\s*/\s*140(?!\d)')
        assert len(seq.findall(pages[n-1]))==1,n
        pages[n-1]=seq.sub('',pages[n-1])
def strip_ws(text):
    return re.sub(r'\s+', '', text)
def count_outlines(entries):
    count=0
    for entry in entries:
        if isinstance(entry,list):
            count+=count_outlines(entry)
        else:
            assert 0<=book.get_destination_page_number(entry)<140
            count+=1
    return count
num=count_outlines(book.outline)
assert num>=29
print(f'合订本共 {len(pages)} 页，书签 {num} 项，内部跳转 {total-outside} 处，外部链接 {outside} 处。')
print('已核对书签和内部跳转的目标页。外部链接只比较网址字符串，不检查远端页面。')
start=5
starts=[]
for row in rows:
    starts.append(start)
    part=PDF/('205-'+row['title']+'.pdf')
    orig=PdfReader(part)
    labels=orig.named_destinations
    texts=extract(part)
    length=int(row['pages'])
    assert len(texts)==len(orig.pages)==length
    if rebuilt is not None:
        key=row['file']
        assert texts==extract(rebuilt/key/(key+'.pdf')),key
    for offset,t in enumerate(texts):
        n=start+offset
        assert strip_ws(t)==strip_ws(pages[n-1]), n
        original=[]
        for link in orig.pages[offset].get('/Annots') or []:
            action=link.get_object()['/A']
            if action['/S']=='/GoTo':
                original.append(start+orig.get_destination_page_number(labels[str(action['/D'])]))
            else:
                assert action['/S']=='/URI'
                original.append(str(action['/URI']))
        assert jumps[n]==original+[2],n
    print(f"{row['id']}  {start:3d}–{start+length-1:3d}  {row['title']}  通过")
    start+=length
assert start==140 and jumps[2]==starts+[140]
assert jumps[1]==[48,75,122,2,3,4]
assert jumps[3]==[48,30,5,62,69,2]
assert jumps[4]==[75,81,99,88,107,114,122,129,134,140,2]
assert jumps[140]==[2,2]
print('目录、导读和补记跳转均通过。19 篇共 135 页，扣除全卷页码及空白后正文提取文本一致，所有分篇链接均保留。')
if rebuilt is not None:
    print('19 篇源码重编译稿的逐页提取文本均与已存分篇一致。')
print('只核对编排和文件一致性，不验证数学证明。')
