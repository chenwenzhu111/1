import numpy as np
from matplotlib.patches import Circle, Polygon
import matplotlib.colors as mcolors

COV={'H':0.31,'C':0.76,'N':0.71,'O':0.66,'F':0.57,'S':1.05}
COL={'C':'#3A3A3A','N':'#3F5FA8','O':'#C43B2E','H':'#EDEDED','F':'#4C9A55','S':'#C9A227'}
RAD={'C':0.30,'N':0.29,'O':0.27,'H':0.17,'F':0.26,'S':0.34}

def bonds_of(P,syms):
    n=len(syms); out=[]
    for i in range(n):
        for j in range(i+1,n):
            d=np.linalg.norm(P[i]-P[j])
            if 0.4<d<1.28*(COV.get(syms[i],.8)+COV.get(syms[j],.8)):
                out.append((i,j,d))
    return out

def lighten(c,f=0.55):
    r,g,b=mcolors.to_rgb(c); return (r+(1-r)*f,g+(1-g)*f,b+(1-b)*f)

def draw_mol(ax,P,syms,R,core_mask=None,rad_scale=1.0,lw_scale=1.0,alpha=1.0,zoff=0.0):
    Q=P@R.T
    bl=bonds_of(P,syms)
    items=[]
    for i,j,d in bl:
        items.append((0.5*(Q[i,2]+Q[j,2])-0.001,'b',i,j,d))
    for i in range(len(syms)):
        items.append((Q[i,2],'a',i,None,None))
    items.sort(key=lambda t:t[0])
    for z,t,i,j,d in items:
        if t=='b':
            x=[Q[i,0],Q[j,0]]; y=[Q[i,1],Q[j,1]]
            mx,my=(x[0]+x[1])/2,(y[0]+y[1])/2
            ax.plot([x[0],mx],[y[0],my],color=COL.get(syms[i],'#888888'),lw=3.0*lw_scale,solid_capstyle='round',alpha=alpha,zorder=1)
            ax.plot([mx,x[1]],[my,y[1]],color=COL.get(syms[j],'#888888'),lw=3.0*lw_scale,solid_capstyle='round',alpha=alpha,zorder=1)
        else:
            s=syms[i]; r=RAD.get(s,0.28)*rad_scale
            c=COL.get(s,'#888888')
            if core_mask is not None and s=='C':
                c='#2B2B2B' if core_mask[i] else '#8E8E8E'
            ax.add_patch(Circle((Q[i,0],Q[i,1]),r,facecolor=c,edgecolor=lighten(c,0.25),lw=0.35,zorder=2))
            # highlight
            ax.add_patch(Circle((Q[i,0]-0.35*r,Q[i,1]+0.35*r),r*0.32,facecolor='white',edgecolor='none',alpha=0.55*alpha,zorder=3))
    return Q
