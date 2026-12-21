import os,re,math
from pathlib import Path
from html import escape
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
os.chdir(Path(__file__).resolve().parent)
W=1320
ink='#152D46';slate='#37526A';line='#A3B9CA';white='#FFFFFF'
violet='#4F4397';teal='#006A79';rust='#A23F28'
sea='#BAEFF6';yellow='#FFECAC';rose='#FFADA1';blue='#A5D4FF';lime='#DCF39B'
def mix(a,b,k):
 return '#'+''.join('%02X'%round(int(a[i:i+2],16)*(1-k)+int(b[i:i+2],16)*k) for i in (1,3,5))
font={}
for bold in (0,1):
 for f in ['/System/Library/Fonts/Supplemental/Arial'+(' Bold' if bold else '')+'.ttf','/usr/share/fonts/truetype/liberation2/LiberationSans-'+('Bold' if bold else 'Regular')+'.ttf']:
  if Path(f).exists():
   font[bold]='ArialBold' if bold else 'Arial'
   pdfmetrics.registerFont(TTFont(font[bold],f));break
 else:font[bold]='Helvetica-Bold' if bold else 'Helvetica'
from reportlab.lib.utils import ImageReader
import base64,csv
from io import BytesIO
here=Path.cwd()
def read(k):
 with open(k+'.csv',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
dest=here.parent/'LaTeX' if (here.parent/'LaTeX').is_dir() else here/'figures'
dest.mkdir(exist_ok=True)
art=here.parent/'Artwork' if (here.parent/'Artwork').is_dir() else here/'vector'
art.mkdir(exist_ok=True)
def begin(n,h,title,private=False):
 global p,H,svg,name,export
 H=h;export=here.parent/'Alternatives' if private else dest
 # Legacy drawing IDs map to stable supplement labels and 10.3 figure numbers.
 panels={16:8,9:11,10:12,11:14,12:15,13:16,14:17}
 if n in panels:
  export=here/'Panels';export.mkdir(exist_ok=True);name='S'+str(panels[n])
 else:
  name='Fig'+str({15:7,208:8,108:9,7:10,8:11,111:12,112:13,17:14,115:16}.get(n,n))
 p=Canvas(str(export/(name+'.pdf')),pagesize=(W*.4,H*.4),invariant=True)
 p.setTitle(title);p.scale(.4,.4);p.translate(0,H);p.scale(1,-1);p.setLineJoin(1);p.setLineCap(1)
 svg=[f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="{W}" height="{H}" viewBox="0 0 {W} {H}"><title>{escape(title)}</title>']
 rect(0,0,W,H,white)
def finish():
 p.showPage();p.save()
 (art if export==dest else export).joinpath(name+'.svg').write_text('\n'.join(svg+['</svg>']),encoding='utf-8')
def plane(src,x,y,w,h):
 raw=Path(str(src)+'.png').read_bytes();im=ImageReader(BytesIO(raw));a,b=im.getSize()
 k=min(w/a,h/b);u=a*k;v=b*k;x+=(w-u)/2;y+=(h-v)/2
 # Preserve original samples on an integer nearest-neighbour print grid.
 from PIL import Image
 factor=math.ceil(.4*.71*k*600/72)
 if factor>1:
  buf=BytesIO();Image.open(BytesIO(raw)).resize((a*factor,b*factor),Image.Resampling.NEAREST).save(buf,format="PNG")
  raw=buf.getvalue();im=ImageReader(BytesIO(raw))
 svg.append(f'<image x="{x}" y="{y}" width="{u}" height="{v}" xlink:href="data:image/png;base64,{base64.b64encode(raw).decode()}"/>')
 p.saveState();p.translate(x,y+v);p.scale(1,-1);p.drawImage(im,0,0,u,v);p.restoreState()
def group(n):svg.append(f'<g id="{n}">')
def end():svg.append('</g>')
def style(f,s,w,d=''):
 if f:p.setFillColor(HexColor(f))
 if s:p.setStrokeColor(HexColor(s))
 p.setLineWidth(w);p.setDash([float(k) for k in d.split()] if d else [])
 return f'fill="{f or "none"}" stroke="{s or "none"}" stroke-width="{w}" stroke-linejoin="round" stroke-linecap="round"'+(f' stroke-dasharray="{d}"' if d else '')
def rect(x,y,w,h,f,s=None,l=1.6,r=0,d=''):
 svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" {style(f,s,l,d)}/>')
 p.roundRect(x,y,w,h,r,stroke=int(bool(s)),fill=int(bool(f)))
def circ(x,y,r,f,s=None,l=1.6):
 svg.append(f'<circle cx="{x}" cy="{y}" r="{r}" {style(f,s,l)}/>')
 p.circle(x,y,r,stroke=int(bool(s)),fill=int(bool(f)))
def path(t,f=None,s=ink,w=2,d=''):
 svg.append(f'<path d="{t}" {style(f,s,w,d)}/>')
 a=iter(re.findall(r'[MLCZ]|-?[0-9]+(?:[.][0-9]+)?',t));b=p.beginPath()
 for k in a:
  if k=='Z':b.close()
  else:{'M':b.moveTo,'L':b.lineTo,'C':b.curveTo}[k](*[float(next(a)) for _ in range(6 if k=='C' else 2)])
 p.drawPath(b,stroke=int(bool(s)),fill=int(bool(f)))
def poly(pts,f,s=ink,w=1.5):
 path('M'+' L'.join(f'{x:.2f} {y:.2f}' for x,y in pts)+' Z',f,s,w)
def text(x,y,t,z=24,b=0,col=ink,a='middle'):

 if col==line:col=slate
 svg.append(f'<text x="{x}" y="{y}" fill="{col}" font-family="Arial, Liberation Sans, Helvetica, sans-serif" font-size="{z}" font-weight="{700 if b else 400}" text-anchor="{a}">{escape(t)}</text>')
 p.saveState();p.translate(x,y);p.scale(1,-1);p.setFont(font[b],z);p.setFillColor(HexColor(col))
 {'middle':p.drawCentredString,'start':p.drawString,'end':p.drawRightString}[a](0,0,t);p.restoreState()
def ln(x,y,u,v,c=ink,w=2,d=''):path(f'M{x} {y} L{u} {v}',None,c,w,d)
def arrow(x,y,u,c=ink,w=2.5):
 ln(x,y,u-7,y,c,w);poly([(u-10,y-5.5),(u,y),(u-10,y+5.5)],c,None)
def label(x,y,k,t):
 text(x,y,'('+k+')',29,1,violet if k=='b' else teal,'start');text(x+51,y,t,29,1,ink,'start')
def prism(x,y,h,b,sd,c):
 k=sd*.65; a=y-h/2+k/2;edge=mix(c,ink,.6)
 poly([(x,a),(x+sd,a-k),(x+sd+b,a-k),(x+b,a)],mix(c,white,.43),edge,1.45)
 poly([(x+b,a),(x+b+sd,a-k),(x+b+sd,a-k+h),(x+b,a+h)],mix(c,ink,.23),edge,1.45)
 poly([(x,a),(x+b,a),(x+b,a+h),(x,a+h)],c,edge,1.45)
def grid(x,y,c):
 for j in range(3):
  for i in range(3):rect(x+i*14,y+j*14,11,11,mix(c,ink,[.04,.33,.12,.25,.05,.15,.12,.28,.09][3*j+i]),mix(c,ink,.52),.85,1.4)
def tokens(x,y,c):
 for k in range(4):rect(x+k*16,y,13,16,mix(c,white,.12*k),mix(c,ink,.63),1.3,2)
def tr(x,y,col):
 rect(x,y-35,162,70,mix(col,white,.75),mix(col,ink,.4),1.6,9)
 grid(x+13,y-20,col);arrow(x+62,y,x+84)
 tokens(x+91,y+4,col)
 for j in range(3):
  a=x+97+j*16;b=x+145
  path(f'M{a} {y} C{a} {y-29+j*7} {b} {y-29+j*7} {b} {y}',None,mix(col,ink,.69),1.65)

cols=['#59D4DF','#A9CDFF','#FFA48B','#BCE47D']
