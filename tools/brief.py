"""Build the two-page Chinese overview with ReportLab and two CJK TrueType faces."""
from pathlib import Path
from urllib.parse import quote
import os
import re

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics as fonts
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'output/pdf/205-阶段结论.pdf'
REPO = 'https://github.com/yingqi-z20/205-binary-111'
W, H = A4
M = 48
R = W - M
INK, MUTED, TEAL = '#122F42', '#4A6270', '#00685C'
RULE, PALE, RED = '#B6CECC', '#EAF4F0', '#B13620'

for key, weight in [('Regular', 'Light'), ('Strong', 'Medium')]:
    variable = 'CJK_' + key.upper()
    path = os.environ.get(variable, '/System/Library/Fonts/STHeiti ' + weight + '.ttc')
    index = int(os.environ.get(variable + '_INDEX', '1' if path.endswith('.ttc') else '0'))
    fonts.registerFont(TTFont(key, path, subfontIndex=index))
for key, ttf in [('Sans', 'Vera'), ('Bold', 'VeraBd'), ('Italic', 'VeraIt')]:
    fonts.registerFont(TTFont(key, str(Path(reportlab.__file__).parent / 'fonts' / (ttf+'.ttf'))))

# Use the public edition date for deterministic PDF metadata.
os.environ.setdefault('SOURCE_DATE_EPOCH', '1798314278')
pdf = Canvas(str(OUT), pagesize=A4, invariant=True, pageCompression=1)
pdf.setTitle('205 乘以 3 的正整数次幂，二进制里一定有 111 吗？')
pdf.setAuthor('205 问题研究笔记')
pdf.setSubject('阶段结论与复核范围 · 2026 年 12 月 25 日')
pdf.setCreator('205 research notes')

def rect(x, top, w, h, color):
    pdf.setFillColor(HexColor(color))
    pdf.rect(x, H-top-h, w, h, stroke=0, fill=1)

def line(y, color=RULE):
    rect(M, y, R-M, .65, color)

def text(x, y, s, size=11, face='Regular', color=INK, right=False):
    width = fonts.stringWidth(s, face, size)
    if right:
        x -= width
    assert x >= M-1 and x+width <= R+1, (s, round(x+width-R, 2))
    if face in ('Regular', 'Strong'):
        assert all(ord(ch) in fonts.getFont(face).face.charWidths for ch in s), s
    pdf.setFont(face, size)
    pdf.setFillColor(HexColor(color))
    pdf.drawString(x, H-y, s)
    return x + width

def formula(x, y, s, size=11.2, color=INK, weight=False):
    """Draw single lines with braced superscripts and subscripts."""
    for part in re.split(r'([_^]\{[^}]+\})', s):
        if not part:
            continue
        small = part[0] in '_^'
        offset = (-.42 if part[0]=='^' else .22)*size if small else 0
        word = part[2:-1] if small else part
        if small:
            # Retain exponents and indices when the displayed formula is copied.
            value = part[0] + ('(' + word + ')' if ' ' in word else word)
            payload = ('\ufeff' + value).encode('utf-16-be').hex()
            pdf.addLiteral('/Span << /ActualText <' + payload + '> >> BDC')
        for chunk in re.findall(r'[A-Za-z]+|[0-9., ]+|[^A-Za-z0-9., ]+', word):
            if chunk[0].isalpha() and chunk[0].isascii():
                face = 'Italic' if not weight else 'Bold'
            elif chunk[0] in '0123456789., ':
                face = 'Bold' if weight else 'Sans'
            else:
                face = 'Strong' if weight else 'Regular'
            x = text(x, y+offset, chunk, size*(.72 if small else 1), face, color)
        if small:
            pdf.addLiteral('EMC')
    return x

def link(x, y, label, path='', size=9.5):
    end = text(x, y, label, size, 'Strong', TEAL)
    rect(x, y+3, end-x, .55, TEAL)
    url = REPO + ('/blob/main/'+quote(path) if path else '')
    pdf.linkURL(url, (x, H-y-5, end, H-y+size+2), relative=0, thickness=0)
    return end

def page(num, label):
    pdf.bookmarkPage('p'+str(num))
    pdf.addOutlineEntry(label, 'p'+str(num))
    text(M, 41, '205', 13, 'Bold', TEAL)
    text(M+41, 41, '二进制禁串研究    /    '+label, 10, 'Strong', TEAL)
    text(R, 41, '研究进度截至 2026 年 12 月 25 日', 9, 'Regular', MUTED, True)
    line(54, TEAL)
    line(781)
    link(M, 803, 'github.com/yingqi-z20/205-binary-111', size=9)
    text(R, 803, '阶段研究稿    /    未经同行评审      '+str(num)+'   /   2', 9, 'Regular', MUTED, True)

def heading(y,s):
    text(M, y, s, 15.5, 'Strong', TEAL)

page(1, '问题与计算')
formula(M, 105, '205 × 3^{m} 的二进制里一定有 111 吗？', 24, INK, True)
formula(M, 140, '只考虑正整数 m。下表中，红色标出乘积里第一次出现的三个连续的 1。', 11, MUTED)
for row, (m, position) in enumerate([(0,'不在题目范围内'), (1,'末尾'), (2,'开头'), (4,'中间')]):
    y = 178 + 29*row
    value = 205*3**m
    digits = f'{value:b}'
    start = digits.find('111')
    if row % 2 == 0:
        rect(M, y-19, R-M, 28, '#F1F5F5')
    text(M+12, y, f'm = {m}', 10.2, 'Sans', MUTED)
    text(M+132, y, f'{value:,}', 11.1, 'Sans', INK, True)
    for i,b in enumerate(digits):
        hit = start>=0 and start<=i<start+3
        text(M+171+13*i, y, b, 13, 'Bold' if hit else 'Sans', RED if hit else INK)
    text(R-12, y, position, 10, 'Regular', MUTED, True)
rect(M, 295, R-M, 79, PALE)
rect(M, 295, 3, 79, TEAL)
formula(M+14, 322, '仍未解决。已有计算排除了 1 ≤ m ≤ 2^{54}，尚未找到反例。', 13, TEAL, True)
formula(M+14, 345, '这个区间有 18,014,398,509,481,984 个指数。对于更大的指数，已排除了若干无限族。', 10.2)
text(M+14, 362, '只要找到一个反例，就能推翻标题中的猜想。', 10.2)
heading(411, '怎样覆盖这么大的区间')
formula(M, 438, '当 m 为奇数时，3^{m} 除以 8 余 3，205 除以 8 余 5，乘积除以 8 余 7。末三位必为 111。')
formula(M, 460, '剩下 2^{53} 个偶数指数。写 m = 2(i + 1)，乘积就等于 1845 × 9^{i}。按 i 的低 18 位分成 16 批。')
text(M, 482, '先筛首尾。高位有舍入疑义时一律保留，再精确检查低位及跨段窗口。')
line(501)
text(M+6, 520, '完成的检查', 10, 'Strong', MUTED)
text(R-6, 520, '尚未排除的偶数指数', 10, 'Strong', MUTED, True)
for i,(s,n) in enumerate([('通过首尾两张筛表',6427984995536),('检查交界处及最低 88 位',822979265008),
                          ('最低 128 位',28851229612),('最低 192 位',135471230),('最低 512 位',0)]):
    y=548+25*i
    line(y-18)
    text(M+6,y,s,10.6,'Strong' if i==4 else 'Regular',TEAL if i==4 else INK)
    text(R-6,y,f'{n:,}',11,'Bold' if i==4 else 'Sans',TEAL if i==4 else INK,True)
line(657)
formula(M, 681, '每行只统计通过之前各轮的指数。若去掉高位筛选，表中数据不再适用。', 10, MUTED)
formula(M, 701, '发布时核对了 16 批记录、首轮计数、极端样本和两张高位表，并逐项对照了小规模算例。', 10, MUTED)
formula(M, 721, '本次没有从头重跑整个区间。未完成的扩展批次不计入 2^{54} 的范围。', 10, MUTED)
link(M,754,'筛选原理与误差界','205/hilo.md')
link(M+139,754,'批次核查记录','205/checkpoints/hilo-audit.txt')
link(M+257,754,'复核指南','VERIFY.md')
pdf.showPage()

page(2, '必要条件与证明边界')
text(M, 103, '一个反例必须长什么样？', 24, 'Strong')
formula(M, 139, '令 E 为使乘积避开 111 的正整数 m 的集合。若 m 属于 E，写 m = 2^{v}q，其中 q 是奇数。')
text(M, 160, '以下限制来自数学论证与有限计算，不要求事先给指数设上限。', 11, 'Regular', MUTED)
rows = [
    ('奇数部分', 'q 与最近的 2^{435} 的倍数相距超过 2^{42}，所以 q > 2^{42}。'),
    ('指数的低位', 'q 的最低 584 位中至少有 11 个 1，最低 535 位中至少有 6 段连续的 1。'),
    ('加减表示', '把 m 写成若干个 ±2^{j} 的和，j 为非负整数，至少需要 10 项。'),
    ('乘积的位数', '乘积有 n 位，其中有 s 个 1，则 s ≥ 41 且 2n − 3s ≥ 35。'),
]
for i,(label, body) in enumerate(rows):
    y = 199+34*i
    line(y-21)
    text(M+4, y, label, 10.5, 'Strong', TEAL)
    formula(M+86, y, body, 10.4)
line(313)
formula(M, 340, '从最低位起以 0 编号。指数中从第 a 位到第 b − 1 位的一段 1 对应 2^{b} − 2^{a}。若只有四段，')
text(M, 361, '至多用八项就能写出这个指数，因而已经排除。各段多长、相隔多远都无妨。')
heading(405, '反例即使存在，也很难成组出现')
formula(M, 434, '任意八项正公差等差数列中，至少一个指数不在 E。', 11.8, INK, True)
formula(M, 457, '若有奇数项，直接看末三位。否则，公差 d 为偶数。令 h 为 3^{d} − 1 中因子 2 的个数。')
formula(M, 478, '八个乘积的最低 h 位相同。由于 3^{d} 除以 8 余 1，取奇次幂再减 1，因子 2 的个数不变，')
formula(M, 499, '每平方一次再减 1 则多一个因子 2。两项下标之差为 1 到 7，其中因子 2 至多两个。')
formula(M, 520, '故两个乘积之差至多含 h + 2 个因子 2。向上再读三位，八组读数两两不同，必有一组是 111。',10.5)
formula(M, 552, '更长的数列上，研究稿给出统一上界。', 11.8, INK, True)
formula(M, 574, '在任意 N 项正整数等差数列中，只要公差为正，属于 E 的项数就是 O(N^{0.829597})。')
formula(M, 594, '常数与首项、公差无关。即便上界成立，一个只含单个元素的集合也完全符合这个估计。')
rect(M, 614, R-M, 107, PALE)
text(M+14, 639, '为什么检查固定长度的首尾还不够？', 12.8, 'Strong', TEAL)
formula(M+14, 663, '固定 k ≥ 8。只要 m 是 2^{k − 2} 的正倍数，乘积的最低 k 位就是向左补零的 11001101。', 10.3)
formula(M+14, 684, '又因 log_{2} 3 无理，在这些指数中，任意固定长度的开头也会无穷多次是 1 后接全零。',10.3)
text(M+14, 705, '这些指数能通过两端检查。要判断是否有反例，还得处理整段中间位及交界处。',10.3)
link(M,750,'初等证明','205/报告.md')
link(M+91,750,'指数形状','205/families.md')
link(M+182,750,'乘积中 1 的个数','205/fold.md')
link(M+311,750,'计数与总稿','output/205-成果导读.md')
link(M+419,750,'续研导读','output/205-续研成果导读.md')
pdf.showPage()
pdf.save()
print(OUT.name)
