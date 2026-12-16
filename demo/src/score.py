"""Shared full-depth scoring. Input files have explicit headers and no row-order requirements."""
import csv, gzip, re, math, statistics, json
from pathlib import Path
from types import SimpleNamespace
from html import escape
from plots import grid,axes,pad

H146=['sr_3p','sr_3p_gtex_utr','lr','lr_gtex_utr','joint_3p_gtex_utr']
SAMPLES=['day0_rep1','day0_rep2','day61_rep1','day61_rep2']
def check(ok,msg):
    if not ok:raise ValueError(msg)
def rows(p,sep="\t"):
    with (gzip.open if p.suffix==".gz" else open)(p,"rt",encoding="utf-8-sig",newline="") as f:
        yield from csv.DictReader(f,delimiter=sep)
def key(id):
    return re.sub(r'\.\d+(?=_PAR_Y$|$)',"",id.split('|')[0])
def read_tpm(p,raw=False):
    out={}
    for row in rows(p,"\t" if raw else ","):
        tx=key(row["target_id" if raw else "transcript_id"])
        if not re.fullmatch(r'ENST\d+(?:_PAR_Y)?',tx):continue
        v=float(row["tpm"])
        check(tx not in out and math.isfinite(v) and v>=0,"Invalid TPM or duplicate ID "+tx+" in "+str(p))
        out[tx]=v
    check(out,"Empty TPM table "+str(p))
    return out
def table(p,data,sep="\t"):
    with p.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter=sep,lineterminator="\n")
        w.writeheader(); w.writerows(data)
def corr(x,y):
    check(len(x)==len(y)>2 and min(x)<max(x) and min(y)<max(y),"Invalid correlation input")
    a,b=statistics.mean(x),statistics.mean(y)
    return sum((u-a)*(v-b) for u,v in zip(x,y))/math.sqrt(sum((u-a)**2 for u in x)*sum((v-b)**2 for v in y))
def ref_sc(bulk,fits):
    ids=sorted(set(bulk).intersection(fits[H146[0]]))
    check(all(fits[m].keys()==fits[H146[0]].keys() for m in H146),"H146 transcript sets changed between fits")
    pos=[i for i in ids if bulk[i]>0]
    y=[math.log10(bulk[i]+.01) for i in pos]
    # All five panels use the same bins and bounds, including zero estimates.
    extent=[0.0]
    for m in H146:
        extent.extend((min(fits[m][i] for i in pos), max(fits[m][i] for i in pos)))
    xr=pad([math.log10(v+.01) for v in extent])
    panels={};scores={}
    for m in H146:
        x=[math.log10(fits[m][i]+.01) for i in pos]
        scores[m]=corr(x,y)
        panels[m]=grid(x,y,xr)
    return ids,pos,panels,scores
def events(data,readfit):
    assay=list(rows(data/'qpcr.tsv'))
    members=list(rows(data/'event-isoforms.tsv'))
    check(len(assay)==len({r["event"] for r in assay})==9,"Expected nine unique events")
    mapping={(z["event"],state):[key(x["transcript_id"]) for x in members if x["event"]==z["event"] and x["state"]==state] for z in assay for state in ["include","exclude"]}
    check(all(ids and len(ids)==len(set(ids)) for ids in mapping.values()),"Check exon assignments")
    detail=[];pred=[];rs={}
    for mode in ['SR','SR_LR']:
        logit={}
        for sample in SAMPLES:
            values=readfit(sample,mode)
            for z in assay:
                ev=z["event"]
                inc,exc=(sum(values[t] for t in mapping[ev,st]) for st in ("include","exclude"))
                check(min(inc,exc)>0,"Zero support for "+z["symbol"]+" in "+sample)
                logit[sample,ev]=math.log2(inc/exc)
                detail.append(dict(mode=mode,sample=sample,event=ev,inclusion_tpm=inc,
                                   exclusion_tpm=exc,psi=inc/(inc+exc),log2_odds=logit[sample,ev]))
        for z in assay:
            ev=z["event"]
            x=[logit[s,ev] for s in SAMPLES]
            pred.append(dict(mode=mode,symbol=z['symbol'],event=ev,delta_log2_odds=statistics.mean(x[2:])-statistics.mean(x[:2]),observed_minus_ddCt=float(z['observed_minus_ddCt'])))
        rs[mode]=corr([r["delta_log2_odds"] for r in pred if r["mode"]==mode],[float(z["observed_minus_ddCt"]) for z in assay])
    return detail,pred,rs
def report(output,pred,sc):
    """Display only the requested data. Each figure is rendered from its own values."""
    qs={};panels={};r={}
    if pred:
        for m in ('SR','SR_LR'):
            q=qs[m]=[SimpleNamespace(symbol=f['symbol'],delta_log2_odds=float(f['delta_log2_odds']),
                                  observed_minus_ddCt=float(f['observed_minus_ddCt'])) for f in pred if f['mode']==m]
            r[m]=corr([z.delta_log2_odds for z in q],[z.observed_minus_ddCt for z in q])
    if sc:
        ids,pos,panels,scores=sc
        r.update(scores)
    demo="both" if qs and sc else ("neurodiff" if qs else "h146")
    template=Path(__file__).with_name(demo+".html")
    s=template.read_text()
    top=max([2]+[max(p[2]) for p in panels.values()])
    for m,v in r.items():
        lab={"SR":"NeuroDiff, short reads","SR_LR":"NeuroDiff, short and long reads"}.get(m,"H146, "+m)
        desc="Nine exon changes compared with RT-qPCR." if m in qs else "Single-cell and matched bulk transcript TPM. Both axes use log10(TPM + 0.01)."
        s=s.replace("@@FIG_"+m+"@@",axes(m,lab,desc,m in qs,r,qs,panels,top))
        s=s.replace("@@R_"+m+"@@",f'{v:.4f}')
    for ref,alt,n in [("SR","SR_LR","nd"),(H146[0],H146[1],"sr"),(H146[2],H146[3],"lr"),(H146[3],H146[4],"joint"),(H146[1],H146[4],"joint_sr")]:
        if alt not in r:continue
        action='raises' if r[alt]>r[ref] else 'lowers' if r[alt]<r[ref] else 'keeps'
        s=s.replace('@@CHANGE_'+n+'@@',action)
    if sc:
        # The first six rows in the CSV displayed here are the actual saved rows.
        saved=output.parent/"H146_TPM.csv"
        with saved.open(encoding="utf-8") as f:
            sample=[next(f).strip() for _ in range(7)]
        data=list(csv.reader(sample))
        output_table='<div style="overflow:auto" tabindex="0"><table style="width:100%;text-align:right;border-collapse:collapse;font-size:13px;color:#214256"><caption style="text-align:left;margin:0 0 9px">First six rows of H146_TPM.csv, shown to six significant digits</caption>'
        for j,entries in enumerate(data):
            tag='th' if not j else 'td'
            output_table+='<tr>'+''.join('<'+tag+' style="border-bottom:1px solid #dce6eb;padding:8px 6px;white-space:nowrap">'+escape(v if not j or not k else format(float(v),".6g"))+'</'+tag+'>' for k,v in enumerate(entries))+'</tr>'
        s=s.replace('@@EXAMPLE@@',output_table+'</table></div>')
    if qs:
        for m in qs:
            x=next(z for z in qs[m] if z.symbol=='ITGB1')
            s=s.replace('@@ITGB1_'+m+'@@',f'{x.delta_log2_odds:+.2f}')
    s=s.replace('@@NOTICE@@','')
    check("@@" not in s,"Unresolved page tokens")
    output.write_text(s,encoding="utf-8")
def export_sc(dest,methods):
    # Export every transcript shared by the fitted estimates, including undetected bulk rows.
    with dest.open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(["transcript_id"]+H146)
        for tx in sorted(methods[H146[0]]):
            w.writerow([tx]+[format(methods[m][tx],".15g") for m in H146])
def export_bulk(dest,pred):
    joint={x["event"]:x for x in pred if x["mode"]=="SR_LR"}
    table(dest,[dict(event=x["event"],gene=x["symbol"],delta_sr=x["delta_log2_odds"],qpcr=x["observed_minus_ddCt"],
                     delta_joint=joint[x["event"]]["delta_log2_odds"]) for x in pred if x['mode']=='SR'],",")
