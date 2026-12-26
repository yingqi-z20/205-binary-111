"""Render existing notes and text evidence, offline. Requires pandoc 3.15."""
import re, json, html, subprocess
from pathlib import Path
from urllib.parse import unquote
from concurrent.futures import ThreadPoolExecutor
here=Path(__file__).resolve().parent
base=here.parent
groups={'阅读指南':['报告','目录','README','暂停记录']}
titles={'报告':'阶段报告','目录':'全部专题目录','README':'详细结果与复算命令','暂停记录':'计算进度与未完成项目'}
for line in (base/'目录.md').read_text().splitlines():
    if line.startswith('## '):
        category=line[3:]
        groups[category]=[]
    match=re.match(r'^- (\d+)　\[(.+)\]\(([^)]+)\.md\)$',line)
    if match:
        num,label,k=match.groups()
        groups[category].append(k)
        label=label.replace(r'\log_2','log₂').replace(r'\le','≤').replace('$','').replace('{','').replace('}','').replace(r'\tfrac43','4/3')
        titles[k]=num+'　'+label
assert set(titles)=={p.stem for p in base.glob('*.md')}
assert sum(map(len,groups.values()))==len(titles)
def render(k):
    src=(base/(k+'.md')).read_text()
    src=src.replace(' · [离线阅读版](研究手册.html)','')
    r=subprocess.run(['pandoc','--from=markdown','--to=html5','--syntax-highlighting=none','--wrap=none','--math-method=mathml'],input=src,text=True,capture_output=True,check=True)
    assert not r.stderr, (k,r.stderr)
    out=r.stdout
    assert '<script' not in out.lower()
    out=re.sub(r'<colgroup>.*?</colgroup>','',out,flags=re.S)
    out=out.replace('<table','<div class="tbl"><table').replace('</table>','</table></div>')
    out=re.sub(r'<math [^>]*display="block".*?</math>',r'<span class="eq">\g<0></span>',out,flags=re.S)
    return out
with ThreadPoolExecutor(4) as pool: chapters=dict(zip(titles,pool.map(render,titles)))
assets={p.relative_to(base).as_posix():p.read_text() for p in sorted([*base.glob('*'),*base.glob('checkpoints/*')]) if p.suffix in ('.py','.cpp','.hpp','.tsv','.txt','.log','.json') and p.is_file()}
def target(m):
    link=unquote(html.unescape(m[1]))
    if link.startswith(('https://','http://')):
        return m[0]+' rel="noopener noreferrer" target="_blank"'
    if link.startswith('#'):return m[0]
    path,sep,anchor=link.partition('#')
    if path.endswith('.md'):
        assert path[:-3] in chapters,path
        if sep:
            assert ('id="'+anchor+'"') in chapters[path[:-3]],(path,anchor)
        return 'href="#'+path[:-3]+('/'+anchor if sep else '')+'"'
    if path in assets:return 'href="#@'+path+'"'
    raise ValueError('Unresolved relative link: '+path)
chapters={k:re.sub(r'href="([^"]+)"',target,v) for k,v in chapters.items()}
def js(obj):
    return json.dumps(obj,ensure_ascii=False,separators=(',',':')).replace('</script','<\\/script').replace('<!--','\\u003c!--')
result=(here/'index.tmpl').read_text().replace('%%BOOK%%',js([groups,titles,chapters,assets]))
(base/'研究手册.html').write_text(result)
print('pages',len(chapters),'text files',len(assets),'formulas',sum(v.count('<math ') for v in chapters.values()))
