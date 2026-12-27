"""Draw only observed data, in acquisition order."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
import numpy as np
AXIS_LABEL={'2theta':'2θ (degrees)','tof':'Time of flight (µs)','d':'d-spacing (Å)','Q':'Q (Å⁻¹)'}
def plot_one(job):
    dest,cbd,cid,kind,source,field=job
    ds=Path(dest)
    x,y=np.loadtxt(ds/'profile.xy',unpack=True)
    fig=Figure(figsize=(9,4.75),dpi=140)
    FigureCanvasAgg(fig)
    ax=fig.add_axes((.113,.148,.845,.685))
    fig.text(.065,.913,cbd+'   /   COD '+cid,size=13,weight='bold',color='#112f43')
    fig.text(.065,.857,source.capitalize()+'    '+field,size=9,color='#446277')
    ax.plot(x,y,color='#076b71',linewidth=.75)
    ax.set_xlabel(AXIS_LABEL[kind],fontsize=10)
    ax.set_ylabel('Observed counts' if 'counts' in field else 'Observed intensity',fontsize=10)
    ax.grid(axis='y',color='#dce7ea',linewidth=.55)
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(axis='both',labelsize=9)
    ax.margins(x=.01)
    if np.min(y)<0:ax.axhline(0,color='#778899',linewidth=.5)
    fig.savefig(ds/'profile.png',metadata={'Title':cbd+' COD '+cid,'Description':field},pil_kwargs={'compress_level':4})
    fig.clear()
    return cbd
