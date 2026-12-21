"""Draw Figures 4, 5 and 8 as vector PDF and SVG. See architecture_sources.csv.
The numerical archive uses labeled channels, the journal supplement has case B.
"""
from vector import *
from reportlab.pdfbase.pdfmetrics import stringWidth
aqua='#B3F0F9';sky='#9ECCFF';coral='#FF9D94';mint='#A6DEBF';leaf='#DCF3A1';sand='#FFE49D'
lav='#C9BFF1';gold='#EEBC79';deep='#154E71';forest='#176858';plum='#514584';edge='#B6C9D6'
dark='#112F49';bg='#F3F8FB'
def txt(x,y,t,z=26,b=0,c=ink,a='middle',limit=None):
 if limit:z=min(z,z*limit/stringWidth(t,font[b],z))
 text(x,y,t,z,b,c,a)
def left(x,y,t,z=26,b=0,c=ink,m=None):txt(x,y,t,z,b,c,'start',m)
def block(x,y,w,h,c,s,z=25,b=1):
 rect(x,y-h/2,w,h,mix(c,white,.48),mix(c,ink,.38),1.7,9)
 ss=s.split('|')
 for i,t in enumerate(ss):txt(x+w/2,y+(i-(len(ss)-1)/2)*(z+5)+.33*z,t,z,b if i==0 else 0,ink,limit=w-13)
def flow(x,y,u,v=None,c=slate,d=''):
 if v is None:v=y
 k=(x+u)/2
 path(f'M{x} {y} C{k} {y} {k} {v} {u-9} {v}',None,c,2.6,d)
 poly([(u-11,v-5.6),(u,v),(u-11,v+5.6)],c,None)
def down(x,y,h,c=slate):
 ln(x,y,x,h-6,c,2.5);poly([(x-5,h-9),(x,h),(x+5,h-9)],c,None)
def band(x,y,w,l,t,c):
 rect(x,y,w,57,mix(c,white,.67),r=9)
 rect(x,y,11,57,mix(c,ink,.43),r=5)
 txt(x+44,y+38,l,30,1,ink)
 left(x+76,y+38,t,29,1,dark,w-87)
def stack(x,y,c,n=3,h=42):
 for j in range(n):prism(x+10*j,y-j*2,h,6,18,c)
def key(x,y,j,w=37):
 rect(x,y-14,w,28,cols[j],r=5);txt(x+w/2,y+8,'FNCT'[j],23,1)
def pyramid(x,y):
 for j in range(3):prism(x+28*j,y,32+j*18,13,10,gold)
def mat(x,y,c,sz=22,mode=0):
 for i in range(4):
  for j in range(4):
   k=[[.15,.50,.0,.18],[.58,.04,.25,.05],[.12,.05,.18,.6],[.08,.17,.5,.24]][i][j]
   if mode:k=.06+.7*((i*3+j*5+mode)%7)/7
   rect(x+sz*j,y+sz*i,sz-2,sz-2,mix(mix(c,white,.51),ink,k),r=2)
def draw4():
 begin(4,1540,'Eight paths from MRI sequences to a segmentation')
 for x,t in [(17,'Model'),(325,'MRI'),(548,'Encoding'),(943,'Mixing operation'),(1236,'Decoder')]:
  txt(x,36,t,28,1,deep,'start' if x==17 else 'middle')
 ln(8,53,1312,53,deep,2.5)
 data=[
 ('TransBTS','Early fusion','Joint 3D|convolutions','Spatial attention|on joint tokens',sky),
 ('CKD-TransBTS','Paired streams','','Cross-attention|between pairs',aqua),
 ('mmFormer','Deep fusion','Separate|transformers','Intermodal attention|on projected tokens',lav),
 ('NestedFormer','Deep and skip','Separate|encoders','Spatial then cross-|modality attention',lav),
 ('M²FTrans','Masked attention','Separate|encoders','Masked attention|with fusion tokens',lav),
 ('FMC-Net','Spectral completion','Shared|encoder','',mint),
 ('MMITS','Regional fusion','Separate Mamba|encoders','Region maps and|spatial fusion',sand),
 ('MCU-Net','Feature completion','Shared Mamba|encoder','',coral)]
 for i,(m,k,enc,op,c) in enumerate(data):
  group('path-'+str(i+1));y=133+155*i
  if i%2:rect(6,y-76,1308,152,bg,r=7)
  rect(9,y-42,8,84,mix(c,ink,.3),r=4)
  left(32,y-4,m,31,1,dark,251);left(32,y+32,k,24,0,slate,252)
  for j in range(4):key(307,y+(j-1.5)*33,j)
  if i==0:
   for j,cj in enumerate(cols):
    flow(346,y+(j-1.5)*33,397,y+(j-1.5)*9,mix(cj,ink,.44))
    prism(400+j*10,y,64,9,14,cj)
   flow(459,y,484);block(489,y,192,88,sky,enc,25);flow(687,y,753)
  elif i==1:
   for j in range(4):
    v=y+(-34 if j in (1,2) else 34)
    flow(348,y+(j-1.5)*33,428,v+(8 if j in (2,3) else -8),mix(cols[j],ink,.45))
   for j,t in enumerate(['T1 + T1ce','FLAIR + T2']):
    v=y-34+68*j;block(432,v,235,58,[coral,leaf][j],t,26);flow(674,v,753,y+(j-.5)*37)
  else:
   ys=y+9 if i in range(2,6) else y
   for j in range(4):
    v=ys+25*(j-1.5)
    flow(347,y+33*(j-1.5),382,v,mix(cols[j],ink,.43));stack(387,v+1,cols[j],2,13)
   block(434,ys,231,84,sky if i<6 else sand,enc,25)
   for j in range(4):
    v=ys+22*(j-1.5);flow(670,v,751,ys+18*(j-1.5),mix(cols[j],ink,.5))
   if i in range(2,6):
    sy=y-54
    path(f'M550 {ys-43} L550 {sy} L1234 {sy} L1234 {y-45}',None,teal,2.5,'6 6')
    down(1234,sy,ys-34,teal)
    rect(688,sy-17,487,33,bg if i%2 else white)
    txt(931,sy+8,['Concatenated skip features','Modality-sensitive gates','Channel fusion at selected scales','Masked mean of skip features'][i-2],23,1,teal)
  yy=y+(9 if i in range(2,6) else 0)
  if op:block(756,yy,369,86,c,op,26)
  else:
   for j,t in enumerate(['SCM|Completion','CMFF|Band fusion'] if i==5 else ['LMSC-Net|Completion','MGSU|Weighting']):
    block(756+j*205,yy,164,86,[leaf,aqua][j],t,24)
   flow(923,yy,955)
  flow(1131,yy,1185);pyramid(1193,yy);end()
 ln(9,1299,1311,1299,deep,2.4)
 for i,s in enumerate(['Early','Intermediate','Late','Multi-stage']):
  x=11+i*329;txt(x+152,1343,s,27,1,dark)
  for j in range(4):
   y=1374+25*j
   rect(x+8,y,27,17,cols[j],slate,1.2,3)
   for h in range(2):
    if i>h:
     ln(x+35+73*h,y+8,x+81+73*h,y+8,slate,2)
     rect(x+81+73*h,y,27,17,[aqua,sand][h],slate,1.1,3)
   flow(x+35+73*min(i,2),y+8,x+80+73*min(i,2),1420,slate)
  join=x+85+73*min(i,2)
  circ(join,1420,11,plum);flow(join+11,1420,x+297)
  for j in range(i,2):rect(x+122+j*72,1410,29,20,[aqua,sand][j],slate,1.2,3)
  if i==3:
   ln(x+133,1382,x+133,1457,plum,3)
   for j in range(4):circ(x+133,1382+25*j,7,plum)
 for j,t in enumerate(['FLAIR','T1','T1ce','T2']):
  key(12+j*142,1504,j);left(58+j*142,1512,t,24,0,slate)
 circ(610,1505,10,plum);left(632,1513,'Fusion',24,0,slate)
 ln(840,1505,916,1505,teal,2.6,'6 5');left(932,1513,'Selected skip paths',24,0,slate)
 finish()
def draw5():
 begin(5,1398,'Operations on MRI features and ordered tokens')
 for i,(t,c) in enumerate(zip(['Cross-attention','Joint self-attention','Weighted fusion','Token merging','Frequency bands','Expert routing','Style modulation','Uncertainty weighting'],[sky,sky,aqua,aqua,mint,mint,coral,coral])):
  x=7+(i%2)*663;y=6+int(i/2)*280
  group('operator-'+str(i+1));band(x,y,644,chr(i+97),t,c)
  def foot(t):txt(x+320,y+250,t,24,0,slate,limit=623)
  if i<2:
   for j,n in enumerate('QKV'):
    z=y+96+j*47
    if i==0:
     key(x+23,z,0 if j==0 else 3,54)
    else:
     for h in range(4):rect(x+12+19*h,z-13,17,26,cols[h],slate,1.2,3)
    flow(x+94,z,x+146)
    block(x+151,z,60,39,[aqua,sky,leaf][j],n,24)
    if j<2:flow(x+216,z,x+274,y+102+j*32)
   mat(x+278,y+75,sky,22)
   flow(x+370,y+118,x+451)
   path(f'M{x+216} {y+190} L{x+470} {y+190} L{x+470} {y+147}',None,slate,2.5)
   poly([(x+464,y+149),(x+476,y+149),(x+470,y+136)],slate,None)
   circ(x+470,y+118,18,white,slate,2);txt(x+470,y+127,'×',29,1)
   flow(x+493,y+118,x+552);stack(x+562,y+120,lav,3,57)
   foot('FLAIR queries attend to T2 keys and values.' if not i else 'All projections use the same joint token set.')
  elif i==2:
   for j in range(4):
    u=x+26+99*j;stack(u,y+107,cols[j],3,43)
    txt(u+21,y+183,'w'+str(j+1),24,1,deep)
    ln(u+21,y+136,u+21,y+156,slate,2)
    ln(u+21,y+191,u+21,y+201,slate,2)
   path(f'M{x+47} {y+201} L{x+452} {y+201} L{x+452} {y+158}',None,slate,2.3)
   circ(x+452,y+137,21,white,slate,2);txt(x+452,y+146,'+',30,1)
   flow(x+478,y+137,x+541);stack(x+554,y+139,lav,3,65)
   foot('Scale each feature map before summation.')
  elif i==3:
   for j in range(4):
    u=x+27+j*153
    for k in range(3):
     rect(u+39*k,y+87,32,34,mix(cols[j],white,k*.21),slate,1.5,4)
     ln(u+16+39*k,y+123,u+55,y+168,slate,2.2)
    rect(u+34,y+166,42,40,cols[j],slate,1.6,5)
   foot('Each group yields one token.')
  elif i==4:
   for j,cj in enumerate([teal,plum,rust]):
    v=y+95+j*50;left(x+21,v+8,['Low','Mid','High'][j],24,1,cj)
    for a in range(36):
     f=lambda k: v+14*math.sin(2*math.pi*k*(j+1)/36)
     ln(x+99+3*a,f(a),x+102+3*a,f(a+1),cj,2.8)
    flow(x+219,v,x+276,v,cj)
    block(x+281,v,110,40,[aqua,lav,coral][j],'Gate',23)
    flow(x+396,v,x+457,y+145+(j-1)*24,cj)
   block(x+461,y+145,161,99,mint,'Band|fusion',25)
   foot('FMC-Net gates three frequency bands.')
  elif i==5:
   for j in range(4):
    rect(x+15+46*j,y+118,40,53,cols[j] if j!=2 else white,slate,1.4,4,'4 4' if j==2 else '')
    txt(x+35+j*46,y+154,'1101'[j],27,1)
   flow(x+201,y+145,x+247);block(x+251,y+145,152,69,sand,'Router',26)
   for j in range(3):
    v=y+93+52*j
    flow(x+408,y+145,x+475,v,forest if j!=1 else line,'' if j!=1 else '4 5')
    block(x+478,v,145,43,mint if j!=1 else '#E7EFF5','Expert '+str(j+1),23)
   foot('MoME routes features by input availability.')
  elif i==6:
   for j,(s,cj) in enumerate([('Style code',sand),('Features',sky)]):
    v=y+102+84*j;block(x+16,v,176,60,cj,s);flow(x+198,v,x+253,v)
   block(x+258,y+144,209,142,aqua,'Scale|and shift',27)
   flow(x+474,y+144,x+536);stack(x+550,y+144,mint,3,69)
   foot('SCAR-Net recalibrates anatomical features.')
  else:
   for j,cj in enumerate([sky,coral]):
    v=y+89+j*69;mat(x+26,v,cj,14,j+1);flow(x+87,v+27,x+154,v+27)
   block(x+159,y+149,220,105,sky,'Normalize|reliabilities',24)
   flow(x+385,y+149,x+441);block(x+445,y+149,182,105,mint,'Weighted|sum',25)
   foot('MCU-Net downweights uncertain features.')
  end()
 band(7,1124,1307,'i','Selective state update',sand)
 for j in range(4):
  x=48+j*151
  block(x,1223,100,45,aqua,'x'+str(j+1),24)
  down(x+50,1248,1283)
  block(x,1311,100,50,sand,'h'+str(j+1),24)
  if j<3:flow(x+104,1311,x+147)
 left(720,1248,'Mamba',30,1,deep)
 left(720,1296,'The current token controls how the',26)
 left(720,1332,'state carries information forward.',26)
 finish()
def triangle(x,y,c):
 for j in range(3):prism(x+j*34,y,53-14*j,12,12,c)
def draw8():
 begin(208,1504,'State-space encoding and fusion with T1ce withheld')
 scans=all(Path('scan'+str(j)+'.png').exists() for j in range(4)) and Path('plate1_gt.png').exists()
 if scans:
  for i,s in enumerate(['FLAIR','T1','T1ce','T2','Reference']):
   x=13+168*i
   rect(x,8,149,167,'#070F1D',r=7)
   plane('scan'+str(i) if i<4 else 'plate1_gt',x+4,12,141,159)
   if i==2:rect(x-3,5,155,173,None,rust,4,9,'9 6')
   rect(x,184,149,41,cols[i] if i<4 else '#E0EAF2',r=6);txt(x+74,213,s,25,1)
  left(889,49,'BraTS 2020   /   Case B',32,1,dark)
 else:
  for i,s in enumerate(['FLAIR','T1','T1ce','T2']):
   block(15+207*i,115,187,95,cols[i],s if i!=2 else 'T1ce|withheld',30)
  left(889,49,'Input configuration',32,1,dark)
 left(890,95,'T1ce withheld',27,1,rust)
 for i,s in enumerate('1101'):
  x=891+104*i
  rect(x,122,88,54,mix(cols[i],white,.2) if i!=2 else white,rust if i==2 else slate,1.5,7,'5 5' if i==2 else '')
  txt(x+44,159,s,31,1,rust if i==2 else ink)
  txt(x+44,211,['F','N','C','T'][i],24,1,slate)
 group('MMITS')
 band(7,251,1306,'a','MMITS    /    Region-specific fusion',aqua)
 for j,i in enumerate([0,1,3]):
  v=365+j*84;key(17,v,i,43);flow(63,v,103)
  block(108,v,181,64,cols[i],'Mamba  ·  '+'FNT'[j],25)
  flow(294,v,328);triangle(332,v,cols[i]);flow(431,v,482)
 block(487,449,166,238,sky,'Mask|features',25)
 flow(657,376,720)
 block(725,376,229,82,mint,'Initial fusion',25)
 down(840,422,476);block(725,526,229,91,leaf,'Learned|region maps',25)
 flow(959,526,1004)
 path('M659 449 L689 449 L689 593 L1098 593 L1098 553',None,slate,2.5)
 poly([(1092,556),(1104,556),(1098,544)],slate,None)
 block(1008,443,180,194,sand,'Spatial|fusion by|region',25)
 flow(1193,443,1230);stack(1243,445,lav,3,91)
 txt(152,628,'Separate encoders',25,1,deep)
 txt(880,633,'Modulation–demodulation fusion',25,1,deep)
 end()
 group('MCU-Net')
 band(7,663,1306,'b','MCU-Net    /    Multi-scale completion and uncertainty weighting',mint)
 for j,i in enumerate([0,1,3]):
  v=789+84*j;key(17,v,i,43);flow(63,v,104)
  flow(312,v,358);triangle(365,v,cols[i]);flow(459,v,514)
 block(109,873,198,236,sky,'Shared|Mamba|encoder',27)
 rect(519,752,294,244,mix(leaf,white,.55),forest,1.8,11)
 txt(666,794,'LMSC-Net',27,1,forest)
 for j,s in enumerate(['Aggregate','Refine','Fill missing slot']):
  block(545,833+62*j,242,43,white,s,24)
  if j<2:down(666,855+62*j,872+62*j)
 flow(819,873,886)
 rect(890,752,247,244,mix(sand,white,.57),mix(sand,ink,.53),1.8,11)
 txt(1014,794,'MGSU',27,1,ink)
 for j,s in enumerate(['Uncertainty','Voxel weights','Weighted sum']):
  block(907,833+j*62,212,43,white,s,24)
  if j<2:down(1014,855+62*j,872+62*j)
 flow(1142,873,1182);pyramid(1196,873)
 txt(1241,952,'Decoder',25,1,deep)
 txt(664,1039,'Levels 1, 3 and 5',24,1,forest)
 txt(1012,1039,'Across sequences',24,1,deep)
 txt(204,1039,'Tied weights',24,1,deep)
 end()
 group('tokens')
 band(7,1071,1306,'c','Token mixing within an encoder',sand)
 ln(655,1155,655,1480,edge,2)
 txt(331,1182,'Self-attention',30,1,deep)
 txt(988,1182,'Selective state-space scan',30,1,deep)
 for j,s in enumerate(['Q','K','V']):
  y=1240+j*63;block(42,y,78,46,[aqua,mint,sky][j],s,26)
  if j<2:flow(126,y,211,1249+42*j)
 mat(218,1212,sky,29)
 flow(338,1269,427)
 path('M126 1366 L450 1366 L450 1300',None,slate,2.6)
 poly([(444,1301),(456,1301),(450,1290)],slate,None)
 circ(450,1269,21,white,slate,2.2);txt(450,1279,'×',29,1)
 flow(477,1269,539);stack(551,1271,lav,3,69)
 for j in range(4):
  x=697+157*j
  block(x,1240,107,50,sky,'x'+str(j+1),25)
  down(x+53,1269,1331)
  block(x,1360,107,52,sand,'h'+str(j+1),25)
  if j<3:flow(x+111,1360,x+152)
 for x,t in [(332,['Each query weights the available values','using its similarity to the keys.']),(988,['Each token updates the state passed','to the next position in the scan.'])]:
  for j,s in enumerate(t):txt(x,1438+j*36,s,25,0,slate)
 end()
 finish()
if __name__=='__main__':
 draw4()
 draw5()
 draw8()
