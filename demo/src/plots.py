"""Render all points using only the Python standard library."""
from collections import Counter,defaultdict
from html import escape as esc
import math
colors=['#440154', '#440256', '#450457', '#450559', '#46075a', '#46085c', '#460a5d', '#460b5e', '#470d60', '#470e61', '#471063', '#471164', '#471365', '#481467', '#481668', '#481769', '#48186a', '#481a6c', '#481b6d', '#481c6e', '#481d6f', '#481f70', '#482071', '#482173', '#482374', '#482475', '#482576', '#482677', '#482878', '#482979', '#472a7a', '#472c7a', '#472d7b', '#472e7c', '#472f7d', '#46307e', '#46327e', '#46337f', '#463480', '#453581', '#453781', '#453882', '#443983', '#443a83', '#443b84', '#433d84', '#433e85', '#423f85', '#424086', '#424186', '#414287', '#414487', '#404588', '#404688', '#3f4788', '#3f4889', '#3e4989', '#3e4a89', '#3e4c8a', '#3d4d8a', '#3d4e8a', '#3c4f8a', '#3c508b', '#3b518b', '#3b528b', '#3a538b', '#3a548c', '#39558c', '#39568c', '#38588c', '#38598c', '#375a8c', '#375b8d', '#365c8d', '#365d8d', '#355e8d', '#355f8d', '#34608d', '#34618d', '#33628d', '#33638d', '#32648e', '#32658e', '#31668e', '#31678e', '#31688e', '#30698e', '#306a8e', '#2f6b8e', '#2f6c8e', '#2e6d8e', '#2e6e8e', '#2e6f8e', '#2d708e', '#2d718e', '#2c718e', '#2c728e', '#2c738e', '#2b748e', '#2b758e', '#2a768e', '#2a778e', '#2a788e', '#29798e', '#297a8e', '#297b8e', '#287c8e', '#287d8e', '#277e8e', '#277f8e', '#27808e', '#26818e', '#26828e', '#26828e', '#25838e', '#25848e', '#25858e', '#24868e', '#24878e', '#23888e', '#23898e', '#238a8d', '#228b8d', '#228c8d', '#228d8d', '#218e8d', '#218f8d', '#21908d', '#21918c', '#20928c', '#20928c', '#20938c', '#1f948c', '#1f958b', '#1f968b', '#1f978b', '#1f988b', '#1f998a', '#1f9a8a', '#1e9b8a', '#1e9c89', '#1e9d89', '#1f9e89', '#1f9f88', '#1fa088', '#1fa188', '#1fa187', '#1fa287', '#20a386', '#20a486', '#21a585', '#21a685', '#22a785', '#22a884', '#23a983', '#24aa83', '#25ab82', '#25ac82', '#26ad81', '#27ad81', '#28ae80', '#29af7f', '#2ab07f', '#2cb17e', '#2db27d', '#2eb37c', '#2fb47c', '#31b57b', '#32b67a', '#34b679', '#35b779', '#37b878', '#38b977', '#3aba76', '#3bbb75', '#3dbc74', '#3fbc73', '#40bd72', '#42be71', '#44bf70', '#46c06f', '#48c16e', '#4ac16d', '#4cc26c', '#4ec36b', '#50c46a', '#52c569', '#54c568', '#56c667', '#58c765', '#5ac864', '#5cc863', '#5ec962', '#60ca60', '#63cb5f', '#65cb5e', '#67cc5c', '#69cd5b', '#6ccd5a', '#6ece58', '#70cf57', '#73d056', '#75d054', '#77d153', '#7ad151', '#7cd250', '#7fd34e', '#81d34d', '#84d44b', '#86d549', '#89d548', '#8bd646', '#8ed645', '#90d743', '#93d741', '#95d840', '#98d83e', '#9bd93c', '#9dd93b', '#a0da39', '#a2da37', '#a5db36', '#a8db34', '#aadc32', '#addc30', '#b0dd2f', '#b2dd2d', '#b5de2b', '#b8de29', '#bade28', '#bddf26', '#c0df25', '#c2df23', '#c5e021', '#c8e020', '#cae11f', '#cde11d', '#d0e11c', '#d2e21b', '#d5e21a', '#d8e219', '#dae319', '#dde318', '#dfe318', '#e2e418', '#e5e419', '#e7e419', '#eae51a', '#ece51b', '#efe51c', '#f1e51d', '#f4e61e', '#f6e620', '#f8e621', '#fbe723', '#fde725']
def col(t):
    return colors[max(0,min(255,round(t*255)))]
def pad(v):
    a,b=min(v),max(v)
    dx=max((b-a)*.035,.12)
    return (a-dx,b+dx)
def grid(x,y,xr):
    yr=pad(y)
    dx=(xr[1]-xr[0])/128
    dy=(yr[1]-yr[0])/108
    counts=Counter()
    for a,b in zip(x,y):
        u,v=(a-xr[0])/dx,(b-yr[0])/dy
        i=math.floor(v)
        j0=round(u-(i%2)/2)
        j1=round(u-((i+1)%2)/2)
        if (u-j1-((i+1)%2)/2)**2+.75*(v-i-1)**2 < (u-j0-(i%2)/2)**2+.75*(v-i)**2:
            i+=1
            j0=j1
        counts[j0,i]+=1
    groups=defaultdict(list)
    for key,value in counts.items():
        groups[value].append(key)
    if sum(counts.values())!=len(y): raise ValueError("Incomplete binning")
    return xr,yr,groups
def fmt(t):
    return str(t).replace('-','−')
def logtick(t):
    return '10'+str(t).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
def correlation_label(left, top, value):
    """Place the correlation inside the plot, clear of the grid and data points."""
    return (f'<g class="correlation" pointer-events="none">'
            f'<rect x="{left+7}" y="{top+6}" width="183" height="29" fill="white"/>'
            f'<text x="{left+13}" y="{top+27}" text-anchor="start" font-size="19" '
            f'font-weight="bold" fill="#075d7d">Pearson <tspan font-style="italic">r</tspan> = {value:.4f}</text></g>')

def axes(m,title,desc,bulk,r,qs,panels,top):
    def col_n(n):
        return col(math.log(n)/math.log(max(top,2)))
    bottom=417 if bulk else 439
    topY=53
    left=73 if bulk else 83
    right=729 if bulk else 623
    ww,hh=right-left,bottom-topY
    w,h=760,bottom+71-38
    if bulk:
        xr=(-9,9);yr=(-5,3)
        xt=range(-8,9,2);yt=range(-4,3)
    else:
        xr,yr,groups=panels[m]
        xt=range(math.ceil(xr[0]),math.floor(xr[1])+1)
        yt=range(math.ceil(yr[0]),math.floor(yr[1])+1)
    xx=lambda x:left+(x-xr[0])*ww/(xr[1]-xr[0])
    yy=lambda y:bottom-(y-yr[0])*hh/(yr[1]-yr[0])
    parts=[]
    put=parts.append
    put(f'<svg xmlns="http://www.w3.org/2000/svg" class="plot" viewBox="0 0 {w} {h}" role="img" aria-labelledby="ti{m} de{m}" font-family="Helvetica Neue, Helvetica, Arial, sans-serif" fill="#263844" font-size="16" text-anchor="middle"><title id="ti{m}">{esc(title)}. Pearson r = {r[m]:.4f}.</title><desc id="de{m}">{esc(desc)}</desc><rect width="100%" height="100%" fill="white"/>')
    def text(x,y,s,attrs=''):
        put(f'<text x="{x:.2f}" y="{y:.2f}" {attrs}>{esc(s)}</text>')
    def line(x1,y1,x2,y2,stroke='#e4ebef',attrs=''):
        put(f'<path d="M{x1:.2f} {y1:.2f}L{x2:.2f} {y2:.2f}" stroke="{stroke}" fill="none" {attrs}/>')
    put('<g transform="translate(0 -38)">')
    put('<g fill="#536573" font-size="15.5">')
    for v in xt:
        line(xx(v),topY,xx(v),bottom,'#b4c4cb' if bulk and v==0 else '#e4eaee')
        text(xx(v),bottom+24,fmt(v) if bulk else logtick(v))
    for v in yt:
        line(left,yy(v),right,yy(v),'#b4c4cb' if bulk and v==0 else '#e4eaee')
        text(left-13,yy(v)+5,fmt(v) if bulk else logtick(v),'text-anchor="end"')
    put('</g>')
    text((left+right)/2,bottom+55,'Change in log₂ inclusion odds (day 61 − day 0)' if bulk else 'Single-cell TPM + 0.01','font-size="18"')
    yc=(topY+bottom)/2
    text(20,yc,'RT-qPCR (−ΔΔCt)' if bulk else 'Bulk TPM + 0.01',f'transform="rotate(-90 20 {yc})" font-size="18"')
    if bulk:
        # Label each measured exon. Identical axes keep the two time contrasts comparable.
        offsets={'SR':dict(PREPL=(0,-15),DAAM1=(0,-15),GABRG2=(0,-15),OXR1=(0,27),EPRS1=(0,-16),CADPS=(0,26),ITGB1=(0,-15),NRCAM=(-13,-12),GSK3B=(0,26)),
                 'SR_LR':dict(PREPL=(0,-15),DAAM1=(0,-15),GABRG2=(0,-15),OXR1=(-14,26),EPRS1=(14,4),CADPS=(0,26),ITGB1=(-14,-8),NRCAM=(-4,-16),GSK3B=(12,-7))}[m]
        for z in qs[m]:
            x,y=xx(z.delta_log2_odds),yy(z.observed_minus_ddCt)
            sx,sy=offsets[z.symbol]
            anchor='end' if sx<=-10 else 'start' if sx>=10 else 'middle'
            tip=f'{z.symbol} • Δ log₂ odds {z.delta_log2_odds:+.3f}  ·  RT-qPCR {z.observed_minus_ddCt:+.3f}'
            put(f'<g data-gene="{z.symbol}" data-tip="{esc(tip)}"><title>{esc(tip)}</title><circle cx="{x:.2f}" cy="{y:.2f}" r="6.4" fill="#246278" stroke="white" stroke-width="1.65"/>')
            text(x+sx,y+sy,z.symbol,f'text-anchor="{anchor}" font-size="15.2" font-weight="500" stroke="#fff" stroke-width="3" paint-order="stroke" fill="#174b61"')
            put('</g>')
    else:
        dx=ww/128
        dy=hh/108
        shape=' '.join(f'{dx*x:.3f},{dy*y:.3f}' for x,y in [(0,-2/3),(.5,-1/3),(.5,1/3),(0,2/3),(-.5,1/3),(-.5,-1/3)])
        stops=''.join(f'<stop offset="{i/32:.4f}" stop-color="{col(i/32)}"/>' for i in range(33))
        put(f'<defs><polygon id="hex{m}" points="{shape}"/><linearGradient id="grad{m}" x2="0" y1="1" y2="0">{stops}</linearGradient></defs>')
        put('<g class="bins" stroke-width=".3">')
        # Group by count so each hexagon retains its exact value for inspection.
        for n in sorted(groups):
            colour=col_n(n)
            put(f'<g data-n="{n}" fill="{colour}" stroke="{colour}">')
            for j,i in groups[n]:
                x=left+dx*(j+(i%2)/2);y=bottom-dy*i
                put(f'<use href="#hex{m}" x="{x:.2f}" y="{y:.2f}"/>')
            put('</g>')
        put('</g>')
        lo=max(yr[0],xr[0]);hi=min(yr[1],xr[1])
        line(xx(lo),yy(lo),xx(hi),yy(hi),'#435158','stroke-dasharray="6 5" stroke-width="1.6" pointer-events="none"')
        ly=131; lmax=327; lx=660
        text(lx-3,96,'Transcripts','text-anchor="start" font-size="15"')
        text(lx-3,114,'per hexagon','text-anchor="start" font-size="15"')
        put(f'<rect x="{lx}" y="{ly}" width="20" height="{lmax-ly}" fill="url(#grad{m})"/>')
        for n in [10**i for i in range(math.floor(math.log10(top))+1)]:
            y=lmax-math.log(n)/math.log(top)*(lmax-ly)
            line(lx+15,y,lx+20,y,'#fff','stroke-width="1.3"')
            text(lx+28,y+4.5,f'{n:,}','text-anchor="start" font-size="14" fill="#455b68"')
    put(correlation_label(left,topY,r[m]))
    put('</g></svg>')
    return ''.join(parts)
