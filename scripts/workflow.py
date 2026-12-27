from PIL import Image, ImageDraw, ImageFont
from pathlib import Path
P=Path(__file__).resolve().parents[1]
im=Image.new("RGB",(1920,1230),"#F6F8FC")
d=ImageDraw.Draw(im)
navy="#142E48"; teal="#006B67"; grey="#435D74"; orange="#98451F"
def t(x,y,s,size,c=navy,b=False):
    f=ImageFont.truetype("C:/Windows/Fonts/segoeui"+("b" if b else "")+".ttf",size)
    d.text((x,y),s,font=f,fill=c,anchor="lt")
def box(x,y,w,h,bg,stroke):
    d.rounded_rectangle((x,y,x+w,y+h),22,bg,stroke,3)
def arrow(x,y,x2,y2,c=teal):
    d.line((x,y,x2,y2),c,5)
    dx,dy=(1 if x2>x else -1 if x2<x else 0),(1 if y2>y else -1 if y2<y else 0)
    d.polygon([(x2,y2),(x2-dx*17+dy*10,y2-dy*17+dx*10),(x2-dx*17-dy*10,y2-dy*17-dx*10)],fill=c)
t(84,56,"CBD   /   CRYSTAL DATABASE",25,teal,True)
t(80,111,"Experimental powder diffraction from COD",60,navy,True)
t(83,203,"Each CBD record links one observed intensity series to its coordinates, original deposit and crystallographic metadata.",30,grey)
def card(x,y,n,title,lines,w=530,bg="white",stroke="#CBD9E5",accent=teal):
    box(x,y,w,220,bg,stroke)
    t(x+30,y+29,n,25,accent,True)
    t(x+86,y+24,title,32,navy,True)
    for i,s in enumerate(lines):t(x+30,y+88+i*39,s,25,grey)
card(80,300,"01","Acquire COD inventory",["Fetch official archives and ID lists.","Record versions, checksums and","availability in SQLite."])
card(695,300,"02","Scan deposited data",["Inspect CIF and companion files.","Find powder loops and separate","observations from calculations."])
card(1310,300,"03","Validate each series",["Pair observed counts or intensity","with 2θ, d, Q or TOF. Check range,","step and point count if inferred."],bg="#E1F4EF",stroke=teal)
arrow(610,410,695,410);arrow(1225,410,1310,410)
arrow(1575,520,1575,660)
t(1595,568,"ACCEPT",23,teal,True)
card(1310,660,"04","Preserve originals",["Save CIF, available HKL and other","profile sources. Log retrieval time,","size, URL and SHA-256."])
card(695,660,"05","Extract and verify",["Keep measured and processed","series separate. Preserve errors,","check cell volume, leave gaps blank."])
card(80,660,"06","Publish CBD records",["Assign CBD IDs and map to COD.","Write source files, metadata JSON,","two-column XY and a profile plot."],bg="#E1F4EF",stroke=teal)
arrow(1310,770,1225,770);arrow(695,770,610,770)
d.line((1430,520,1430,588,1265,588),orange,4)
arrow(1265,588,1225,588,orange)
t(94,570,"LOG EXCLUSIONS",23,orange,True)
t(327,568,"Calculated only, reflections only or no recoverable coordinate pair",25,grey)
arrow(345,880,345,958)
box(80,958,1760,194,navy,navy)
t(115,991,"Delivery and audit",33,"white",True)
t(115,1052,"Manifest CSV   /   Phase mapping CSV   /   SQLite inventory   /   Per-profile folders   /   Coverage report",30,"#CEEEE9")
t(115,1100,"Recheck source hashes, XY values and record links. Keep retrieval failures separate from confirmed exclusions.",25,"#D7E3EF")
im.save(P/"reports"/"workflow.png")

