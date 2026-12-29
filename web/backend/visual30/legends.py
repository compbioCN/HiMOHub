import os
import fitz,colorsys,math,csv,io
from pathlib import Path
from PIL import ImageColor
import numpy as np
ROOT=Path(os.environ['HIMOHUB_ARIAL_DIR'])
def subtype_colors(sc):
 mapping={s['key']:s['color'] for i in range(260)for s in sc.info(i)['fields']['subtype']}
 ret={};counts={}
 for k in sorted(mapping):
  orig=mapping[k];a=counts.get(orig,0);counts[orig]=a+1
  h,ls,s=colorsys.rgb_to_hls(*(j/255 for j in ImageColor.getrgb(orig)))
  c=orig
  while c in ret.values():
   rgb=colorsys.hls_to_rgb((h+((a*.61803)%1-.5)*.156)%1,.36+.33*((a*.4142)%1),.47+.38*((a*.75487)%1))
   c='#%02X%02X%02X'%tuple(round(z*255)for z in rgb)
   a+=1
  ret[k]=c
 assert len(ret)==len(set(ret.values()))==258
 return ret
def legend(data,manifest,titles):
 doc=fitz.open()
 font=fitz.Font(fontfile=str(ROOT/'ARIAL.TTF'))
 bold=fitz.Font(fontfile=str(ROOT/'ARIALBD.TTF'))
 rows={k:[]for k in manifest['dimensions']}
 for row in csv.DictReader(io.StringIO(data),delimiter='\t'):
  rows[row['field']].append(row)
 for level,rs in rows.items():
  if len(rs)<=23 and level not in ('subtype','disease'):continue
  for start in range(0,len(rs),48):
   page=doc.new_page(width=612,height=842)
   tw=fitz.TextWriter(page.rect)
   def write(x,y,t,f=font,size=10):
    tw.append((x,y),t,font=f,fontsize=size)
   def right(x,y,t,f=font,size=10):
    write(x-f.text_length(t,fontsize=size),y,t,f,size)
   write(32,37,titles[level],bold,15);right(578,37,str(start+1)+'–'+str(min(start+48,len(rs)))+' of '+str(len(rs)),bold,12)
   write(32,56,manifest['project'],font,10);right(578,56,f"{manifest['profiles']:,} profiles")
   page.draw_line((32,64),(578,64),color=(.15,.41,.66),width=.8)
   write(52,81,'Group',bold);right(506,81,'Profiles',bold);right(578,81,'%',bold)
   for j,v in enumerate(rs[start:start+48]):
    y=99+j*15
    rgb=tuple(n/255 for n in ImageColor.getrgb(v['color']))
    page.draw_rect((32,y-8,42,y+1),fill=rgb,color=None)
    lab=v['label'];size=min(10,378/font.text_length(lab,fontsize=1))
    assert size>=9,(level,lab,size)
    write(52,y,lab,size=size);right(506,y,f"{int(v['profiles']):,}")
    pct=float(v['percent']);right(578,y,'<0.01' if pct<.01 else f'{pct:.2f}')
   tw.write_text(page)
 if not len(doc):return None
 doc.subset_fonts()
 data=doc.tobytes(garbage=4,deflate=True)
 with fitz.open(stream=data,filetype='pdf')as verify:
  for p in verify:
   assert all('Arial' in f[3]for f in p.get_fonts()),p.get_fonts()
 return data
