"""Assemble Figure 1 (180 mm wide, 450 dpi, RGB): DEM map on top, field photographs in one row below.
Usage: python3 00_Figure1_assemble.py <panel_dir> <out_prefix> photo1.jpg [photo2.jpg ...]"""
import sys, os
from PIL import Image, ImageDraw, ImageFont
Image.MAX_IMAGE_PIXELS=None
src, out, photos = sys.argv[1], sys.argv[2], sys.argv[3:]
DPI=450; MM=DPI/25.4
W=round(180*MM); G=round(1.5*MM)
dem=Image.open(os.path.join(src,'QB-dem-2.tif')).convert('RGB')
dh=round(W*dem.height/dem.width); dem=dem.resize((W,dh),Image.LANCZOS)
n=len(photos); pw=(W-(n-1)*G)//n; ph=round(pw*2/3)
H=dh+G+ph
fig=Image.new('RGB',(W,H),'white'); fig.paste(dem,(0,0))
pos=[(0,0)]
for k,f in enumerate(photos):
    im=Image.open(os.path.join(src,f)).convert('RGB')
    r=im.width/im.height
    if r>1.5: nw=round(im.height*1.5); im=im.crop(((im.width-nw)//2,0,(im.width-nw)//2+nw,im.height))
    elif r<1.5: nh=round(im.width/1.5); im=im.crop((0,(im.height-nh)//2,im.width,(im.height-nh)//2+nh))
    x=k*(pw+G) if k<n-1 else W-pw
    fig.paste(im.resize((pw,ph),Image.LANCZOS),(x,dh+G)); pos.append((x,dh+G))
fnt=ImageFont.truetype('/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf', round(10/72*DPI))
d=ImageDraw.Draw(fig)
for L,(px,py) in zip('ABCDEFG',pos):
    bx=d.textbbox((0,0),L,font=fnt); w=bx[2]-bx[0]; h=bx[3]-bx[1]; pad=round(0.9*MM)
    d.rectangle([px,py,px+w+2*pad,py+h+2*pad],fill='white')
    d.text((px+pad-bx[0],py+pad-bx[1]),L,font=fnt,fill='black')
fig.save(out+'.tiff',dpi=(DPI,DPI),compression='tiff_adobe_deflate')
fig.save(out+'.jpg',dpi=(DPI,DPI),quality=95)
print(out, W,H,'px', round(W/MM,1),'x',round(H/MM,1),'mm')
