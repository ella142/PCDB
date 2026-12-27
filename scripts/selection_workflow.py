"""Render the current SVG workflow with the matching editable PDF and PNG."""
from pathlib import Path
import runpy, shutil, subprocess
import xml.etree.ElementTree as ET
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor

project = Path(__file__).resolve().parents[1]
runpy.run_path(str(project/"scripts/draw_cbd_nature_workflow.py"),run_name="__main__")
base=project/"reports/nature_figures/CBD_profile_selection"
svg=ET.parse(base.with_suffix(".svg")).getroot()
_,_,w,h=map(float,svg.get("viewBox").split())
for family,file in [("Arial","arial.ttf"),("ArialBold","arialbd.ttf")]:
    pdfmetrics.registerFont(TTFont(family,str(Path("C:/Windows/Fonts")/file)))
c=canvas.Canvas(str(base.with_suffix(".pdf")),pagesize=(w,h))
c.setTitle("Selection of COD profiles with coordinates and intensity in one file")
for element in svg.iter():
    shape=element.tag.split("}")[-1]
    if shape not in {"text","circle","rect","line","polygon"}:continue
    a=element.attrib
    q=lambda k: float(a.get(k,0))
    c.saveState()
    fill=a.get("fill","none")
    stroke=a.get("stroke","none")
    if fill!="none":c.setFillColor(HexColor(fill))
    if stroke!="none":c.setStrokeColor(HexColor(stroke))
    c.setLineWidth(q("stroke-width") or .6)
    opt={"stroke":int(stroke!="none"),"fill":int(fill!="none")}
    if shape=="rect":
        c.roundRect(q("x"),h-q("y")-q("height"),q("width"),q("height"),q("rx"),**opt)
    elif shape=="circle":
        c.circle(q("cx"),h-q("cy"),q("r"),**opt)
    elif shape=="line":
        c.line(q("x1"),h-q("y1"),q("x2"),h-q("y2"))
    elif shape=="polygon":
        pen=c.beginPath()
        for i,pt in enumerate(a["points"].split()):
            x,y=map(float,pt.split(","))
            (pen.moveTo if i==0 else pen.lineTo)(x,h-y)
        pen.close()
        c.drawPath(pen,**opt)
    elif shape=="text":
        c.setFont("ArialBold" if q("font-weight")==700 else "Arial",q("font-size"))
        draw=c.drawCentredString if a.get("text-anchor")=="middle" else c.drawString
        draw(q("x"),h-q("y"),element.text)
    c.restoreState()
c.showPage()
c.save()
subprocess.run(["pdftoppm","-singlefile","-png","-r","320",str(base.with_suffix(".pdf")),str(base)],check=True)
shutil.copyfile(base.with_suffix(".png"),project/"reports/profile_selection_workflow.png")
