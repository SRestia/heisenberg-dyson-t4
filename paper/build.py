from pathlib import Path
import re, subprocess
D=Path(__file__).resolve().parent
out=D/'tmp/pdfs'
out.mkdir(parents=True,exist_ok=True)
s=(D.parent/'manuscript/heisenberg-dyson-t4.md').read_text('utf-8-sig')
assert not any(x.count('$')%2 for x in s.split('$$'))
assert set(map(str,range(1,29)))<=set(re.findall(r'\\tag\{(.*?)\}',s))
t=r"""\documentclass[a4paper,11pt]{article}
\usepackage{xeCJK,amsmath,amssymb,graphicx,geometry,xcolor,hyperref}
\hypersetup{pdfauthor={Shuo Zhang}}
\geometry{left=22mm,right=22mm,top=21mm,bottom=21mm}
\setCJKmainfont{SimSun}[BoldFont=Microsoft YaHei]
\setmainfont{Cambria}
\setCJKsansfont{Microsoft YaHei}
\definecolor{ink}{HTML}{142F43}
\definecolor{deep}{HTML}{005A65}
\hypersetup{colorlinks=true,urlcolor=deep,linkcolor=deep,bookmarksnumbered=false,pdftitle={三维量子 Heisenberg 铁磁体的首个磁化相互作用项}}
\pagestyle{empty}\setlength\parindent{0pt}\setlength\parskip{4pt plus 1pt minus 1pt}
\linespread{1.18}\raggedbottom\emergencystretch=4em
\setcounter{secnumdepth}{-1}
\newsavebox{\eqb}
\newcommand{\eq}[2]{\par\begingroup\setbox\eqb=\hbox{$\displaystyle #1$}%
\ifdim\wd\eqb>.89\linewidth\typeout{SCALE \the\wd\eqb\space LINE \the\inputlineno}\fi
\noindent\makebox[\linewidth][c]{\ifdim\wd\eqb>.89\linewidth\resizebox{.89\linewidth}{!}{\usebox\eqb}\else\usebox\eqb\fi}\makebox[0pt][r]{\small #2}\par\endgroup}
\begin{document}
\color{ink}
"""
def plain(s):
    s=re.sub(r'([%_&#{}])',r'\\\1',s)
    s=s.replace('–','--').replace('→',r'$\to$').replace('λ',r'$\lambda$').replace('Γ',r'$\Gamma$').replace('α',r'$\alpha$').replace('β',r'$\beta$')
    return s
def prose(s):
    a=re.split(r'(\$[^$]*\$|\[[^\]]+\]\([^\)]+\))',s)
    for i,x in enumerate(a):
        if i%2==0: a[i]=plain(x)
        elif x.startswith('['):
            name,url=x[1:-1].split('](',1)
            a[i]=r'\href{'+url.replace('%',r'\%').replace('#',r'\#')+'}{'+plain(name)+'}' if url.startswith('http') else plain(name)
    s=''.join(a)
    s=re.sub(r'\*\*(.*?)\*\*',r'\\textbf{\1}',s)
    return re.sub(r'§(\d)',r'§\,\1',s)
for n,x in enumerate(s.split('$$')):
    if n%2:
        label=re.findall(r'\\tag\{(.*?)\}',x)
        x=re.sub(r'\\tag\{(.*?)\}','',x)
        t+='\n\\eq{'+x.strip()+'}{'+('('+label[0]+')' if label else '')+'}\n'
        continue
    for line in x.splitlines():
        line=line.strip()
        if line.startswith('#'):
            i=len(line)-len(line.lstrip('#'))
            if i==1: t+='\n\\Large\\bfseries\n'
            if line.startswith('## 附录'): t+='\n\\clearpage\n'
            t+='\n\\'+['','section','section','subsection','subsubsection'][min(i,4)]+r'{\texorpdfstring{\color{'+('deep' if i>1 else 'ink')+'}'+prose(line[i:].strip())+'}{'+prose(line[i:].strip())+'}}\n'
            if i==1:t+='\\normalfont\\normalsize\n'
        else:
            if line.startswith(('* ','- ')):line=r'$\bullet$ '+line[2:]
            if line.startswith(r'$\bullet$') or re.match(r'^\d+\. ',line): t+='\n'
            if re.match(r'^\d+\. ',line):t+='\n'
            t+=prose(line)+'\n'
t=t.replace('**','')
t+='\n\\end{document}\n'
(out/'paper.tex').write_text(t,'utf-8')


for _ in range(2):
    subprocess.run(['xelatex','-no-shell-escape','-interaction=nonstopmode','-halt-on-error','paper.tex'],cwd=out,check=True)
from pathlib import Path
import pymupdf as pdf
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from PIL import Image
import io
D=Path(__file__).resolve().parent
P=D/'tmp/pdfs'
doc=pdf.open(P/'paper.pdf')
w,h=doc[0].rect.width, doc[0].rect.height
print('pages',len(doc),'outline',len(doc.get_toc()))
buf=io.BytesIO()
c=canvas.Canvas(buf,pagesize=(w,h))
for i,page in enumerate(doc):
    c.setStrokeColor(HexColor('#8fb5b6'))
    c.setLineWidth(.45)
    c.line(62,h-43,w-62,h-43)
    c.setFont("Helvetica-Bold",8)
    c.setFillColor(HexColor('#00676B'))
    c.drawString(62,h-36,'MATHEMATICAL PHYSICS   /   HEISENBERG FERROMAGNET')
    c.setFillColor(HexColor('#4D6F7C'))
    c.setFont("Helvetica",8)
    c.drawRightString(w-62,h-36,'PREPRINT     /     22 DECEMBER 2026')
    c.drawString(62,32,'SIMPLE CUBIC LATTICE      +      FIXED SPIN')
    c.drawRightString(w-62,32,'%02d     /     %02d'%(i+1,len(doc)))
    c.showPage()
c.save()
hdr=pdf.open(stream=buf.getvalue(),filetype='pdf')
for i,page in enumerate(doc):
    page.show_pdf_page(page.rect,hdr,i)
    for b in page.get_text('blocks'):
        if b[0]<43 or b[2]>w-40 or b[1]<15 or b[3]>h-18:
            print('bounds',i+1,b[:4],b[4][:40])
doc.save(D/'heisenberg-dyson-t4.pdf',garbage=4,deflate=True)
doc=pdf.open(D/'heisenberg-dyson-t4.pdf')
for start in range(0,len(doc),16):
    img=Image.new('RGB',(880,4*312),'#e0e9ec')
    for i in range(start,min(len(doc),start+16)):
        p=doc[i].get_pixmap(matrix=pdf.Matrix(.36,.36))
        img.paste(Image.frombytes("RGB",(p.width,p.height),p.samples),((i%4)*220,((i-start)//4)*312))
    img.save(P/('review%d.png'%start))
for n in (0,len(doc)//2,len(doc)-1):
    doc[n].get_pixmap(matrix=pdf.Matrix(1.2,1.2)).save(P/('detail%d.png'%n))

