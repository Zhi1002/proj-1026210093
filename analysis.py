# %% 数据来源与样本筛选
from pathlib import Path
import numpy as np
import pandas as pd

D = Path('data')
R = Path('results')
F = Path('figures')
for folder in (R,F):
    folder.mkdir(exist_ok=True)
SEED, B, P = 20261221, 3000, 4999
def save(frame, name):
    frame.to_csv(R / (name+'.csv'), index=False, float_format='%.10g', lineterminator='\n')
    return frame

raw = pd.read_csv(D/'traits.csv')
bac = raw.loc[raw.superkingdom.eq('Bacteria')].copy()
assert bac.species_tax_id.is_unique and bac.species_tax_id.notna().all()
bac['mb'] = bac.genome_size / 1e6
bac['gc'] = bac.gc_content
pairs = bac.dropna(subset=['mb','gc'])
assert (pairs.mb>0).all() and pairs.gc.between(0,100).all()
d = pairs.dropna(subset=['phylum']).reset_index(drop=True)
known = d.dropna(subset=['genus']).reset_index(drop=True)
assert known.groupby('genus').phylum.nunique().max()==1
flow = save(pd.DataFrame(dict(stage=['source','bacteria','paired','phylum','genus'],
                             n=list(map(len,[raw,bac,pairs,d,known])))), 'flow')
print(flow.to_string(index=False))
save(d,'analysis_data')
desc = save(d[['mb','gc']].describe().rename_axis('stat').reset_index(), 'description')
print(desc.round(4).to_string(index=False))
counts = bac.groupby('phylum',dropna=False).size().rename('total').to_frame()
counts['paired'] = pairs.groupby('phylum',dropna=False).size().reindex(counts.index,fill_value=0)
counts['fraction'] = counts.paired/counts.total
save(counts.reset_index(), 'availability')
print(counts.nlargest(7,'paired').round(3))
print(pd.crosstab(bac.gc.isna(),bac.mb.isna()))

# %% 不同层级上的相关与斜率
def center(v, g):
    return v - v.groupby(g).transform('mean')

def fit(x,y):
    x,y = np.asarray(x,float),np.asarray(y,float)
    u,v = x-x.mean(),y-y.mean()
    xx,yy,xy = u@u,v@v,u@v
    beta = xy/xx
    return dict(n=len(x), r=xy/np.sqrt(xx*yy), slope=beta, intercept=y.mean()-beta*x.mean(),
                r2=xy**2/(xx*yy), Sxx=xx, Sxy=xy)

def compare(frame, group=None):
    x,y=frame.mb,frame.gc
    if group:
        x,y=center(x,frame[group]),center(y,frame[group])
    return fit(x,y)

cases = {'paired':(pairs,None),'pooled':(d,None),'within_phylum':(d,'phylum'),
         'known_genus':(known,None),'known_within_phylum':(known,'phylum'),
         'within_genus':(known,'genus')}
summary = save(pd.DataFrame([dict(model=k,**compare(*v)) for k,v in cases.items()]),'models')
print(summary.round(5).to_string(index=False))
rho = d.mb.rank().corr(d.gc.rank())
pooled,within = compare(d),compare(d,'phylum')
share=1-within['Sxy']/pooled['Sxy']
x,y=d.mb.to_numpy(),d.gc.to_numpy()
z=d.groupby('phylum')[['mb','gc']].transform('mean')
between = (z.mb-x.mean())@(z.gc-y.mean())
assert np.isclose(between+within['Sxy'],pooled['Sxy'])
print('Spearman, between share:',rho,share)
print('Phyla, genera, multi-species genera, species therein:',d.phylum.nunique(),
      known.genus.nunique(),(known.genus.value_counts()>1).sum(), known.genus.duplicated(False).sum())

# %% 分层自助法与各门的相关性
# 排序后按门依次抽样，每次保留原门的样本量；同时保存各门的统计量。
def summom(X,Y):
    return np.stack([X.sum(1),Y.sum(1),(X*X).sum(1),(Y*Y).sum(1),(X*Y).sum(1)],axis=1)

def demean_mom(M,n):
    a,b,c,e,f=M.T
    return np.stack([c-a*a/n,e-b*b/n,f-a*b/n],axis=1)

def metrics(M):
    a,b,c=M.T
    return c/np.sqrt(a*b), c/a

def ci(v):
    return np.quantile(v,[.025,.975])

rng = np.random.default_rng(SEED)
total=np.zeros((B,5))
resid=np.zeros((B,3))
rows=[]
ph_boot={}
groups = list(d.groupby('phylum',sort=True))
for name,g in groups:
    n=len(g)
    ix=rng.integers(0,n,size=(B,n))
    M=summom(g.mb.to_numpy()[ix],g.gc.to_numpy()[ix])
    W=demean_mom(M,n)
    total+=M
    resid+=W
    row=dict(phylum=name,n=n,mean_mb=g.mb.mean(),mean_gc=g.gc.mean())
    if n>=3 and min(g.mb.nunique(),g.gc.nunique())>1:
        row.update(compare(g))
        row['rho']=g.mb.rank().corr(g.gc.rank())
    if n>=50:
        rj,bj=metrics(W)
        ph_boot[name]=bj
        row['r_lo'],row['r_hi']=ci(rj)
        row['b_lo'],row['b_hi']=ci(bj)
    rows.append(row)
ph=save(pd.DataFrame(rows).sort_values(['n','phylum'],ascending=[False,True]),'phyla')
major=ph[ph.n>=50]
print(major.round(4).to_string(index=False))
T=demean_mom(total,len(d))
r0,b0=metrics(T)
rw,bw=metrics(resid)
boot=save(pd.DataFrame(dict(r=r0,slope=b0,within_r=rw,within_slope=bw,
            slope_drop=b0-bw,between_share=1-resid[:,2]/T[:,2],
            slope_P_minus_F=ph_boot['Proteobacteria']-ph_boot['Firmicutes'])),'bootstrap')
print(boot.quantile([.025,.5,.975]).T.round(5))

# %% 在门内打乱 GC，检验共同斜率
rng=np.random.default_rng(SEED+1)
null=np.zeros(P)
for name,g in groups:
    if len(g)<2:
        continue
    u,v=(g.mb-g.mb.mean()).to_numpy(),(g.gc-g.gc.mean()).to_numpy()
    for start in range(0,P,128):
        m=min(128,P-start)
        perm=rng.permuted(np.broadcast_to(v,(m,len(v))),axis=1)
        null[start:start+m]+=(perm*u).sum(1)
null/=within['Sxx']
pvalue=(1+np.count_nonzero(abs(null)>=abs(within['slope'])))/(P+1)
save(pd.DataFrame(dict(null_slope=null)),'permutation')
print('Observed, null 95%, two-sided p:',within['slope'],ci(null),pvalue)

# %% 改变属的权重，并按属整群重抽
rng=np.random.default_rng(SEED+2)
bygen=known.groupby('genus',sort=True)
order=np.concatenate(list(bygen.indices.values()))
sizes=bygen.size().to_numpy()
starts=np.cumsum(sizes)-sizes
gx,gy=known.mb.to_numpy()[order],known.gc.to_numpy()[order]
indices=starts+rng.integers(sizes,size=(B,len(sizes)))
single,_=metrics(demean_mom(summom(gx[indices],gy[indices]),len(sizes)))
# 在物种数不等的属间有放回地抽取相同数量的属，每个抽到的属保留其所有物种。
gm=np.add.reduceat(np.column_stack([np.ones(len(gx)),gx,gy,gx*gx,gy*gy,gx*gy]),starts,axis=0)
cm=np.vstack([gm[rng.integers(len(gm),size=(100,len(gm)))].sum(1) for _ in range(B//100)])
cluster,_=metrics(demean_mom(cm[:,1:],cm[:,0]))
save(pd.DataFrame(dict(one_per_genus=single,cluster_r=cluster)),'genus_draws')
print('One per genus:',np.quantile(single,[.025,.5,.975]),'Cluster CI:',ci(cluster))
loo=save(pd.DataFrame([dict(omit=k,**compare(d[d.phylum!=k])) for k,g in groups]),'leave_one_out')
print(loo.loc[[loo.r.idxmin(),loo.r.idxmax()],['omit','r']])
# 在已知门的完整样本中，另查极端值、缺失与非线性。
bins=save(d.groupby(pd.qcut(d.mb,10),observed=True).agg(n=('gc','size'),mean_mb=('mb','mean'),
          mean_gc=('gc','mean'),median_gc=('gc','median')).reset_index(drop=True),'deciles')
print(bins.round(3).to_string(index=False))
trim=d[d.mb.between(*d.mb.quantile([.01,.99]))]
miss=bac[bac.gc.isna() & bac.mb.notna()]
print('Trimmed r:',compare(trim)['r'],'log r:',np.log2(d.mb).corr(d.gc),
      'known MB without GC median vs paired median:',miss.mb.median(),pairs.mb.median())
print('Within genus and phylum Sxy relative to total (known):',
      compare(known,'genus')['Sxy']/compare(known)['Sxy'],compare(known,'phylum')['Sxy']/compare(known)['Sxy'])
extras=dict(spearman=rho,between_share=share,permutation_p=pvalue,
            r_trim=compare(trim)['r'],r_log=np.log2(d.mb).corr(d.gc),
            mb_missing_gc=miss.mb.median(),mb_paired=pairs.mb.median())
save(pd.DataFrame([extras]),'additional')
assert len(d)==4472 and len(known)==4040 and len(major)==7
assert np.allclose(np.polyfit(x,y,1),[pooled['slope'],pooled['intercept']])
assert np.isfinite(boot.to_numpy()).all() and np.isfinite(cluster).all()
print('Checks passed.')

# %% 同属物种对比的不确定性
# 同属内先中心化，每个属贡献一组三个平方和/乘积和，随后以属为重抽单位。
multi=known[known.genus.duplicated(False)].copy()
u=center(multi.mb,multi.genus)
v=center(multi.gc,multi.genus)
A=pd.DataFrame(dict(xx=u*u,yy=v*v,xy=u*v)).groupby(multi.genus).sum()
assert np.allclose(metrics(A.sum().to_numpy()[None,:])[0][0],compare(known,'genus')['r'])
rng=np.random.default_rng(SEED+3)
ag=A.to_numpy()
gb=ag[rng.integers(len(ag),size=(B,len(ag)))].sum(1)
gr,gs=metrics(gb)
save(pd.DataFrame(dict(r=gr,slope=gs)),'within_genus_boot')
lr,ls=metrics(ag.sum(0)-ag)
save(pd.DataFrame(dict(omit=A.index,r=lr,slope=ls)),'within_genus_loo')
print('Within genus r CI, slope CI, leave-out r:',ci(gr),ci(gs),lr.min(),lr.max())
print('Largest contribution to within-genus Sxx:',A.xx.idxmax(),A.xx.max()/A.xx.sum())
print('Largest 2 phyla | diff slope:',major.iloc[0].slope-major.iloc[1].slope)


# %% 绘图工具与数据覆盖率
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
import pypdfium2 as pdfium
ink,muted,teal,rust,grid,blue = '#152F49','#50687C','#007C79','#BD4C28','#DFE8EC','#37669B'
def start(name,h):
    c=Canvas(str(F/(name+'.pdf')),pagesize=(640,h),invariant=1)
    c.setTitle(name)
    c.setAuthor('Statistical Thinking')
    c.setFillColorRGB(1,1,1)
    c.rect(0,0,640,h,fill=1,stroke=0)
    return c
def end(c,name):
    c.save()
    doc=pdfium.PdfDocument(F/(name+'.pdf'))
    page=doc[0]
    bitmap=page.render(scale=3)
    bitmap.to_pil().save(F/(name+'.png'))
    bitmap.close()
    page.close()
    doc.close()
    if 'get_ipython' in globals():
        from IPython.display import Image, display
        display(Image(filename=str(F/(name+'.png')),width=830))
def txt(c,x,y,s,sz=12,col=ink,align='l',bold=False):
    c.setFont('Helvetica-Bold' if bold else 'Helvetica',sz)
    c.setFillColor(HexColor(col))
    {'l':c.drawString,'m':c.drawCentredString,'r':c.drawRightString}[align](x,y,str(s))
def line(c,x0,y0,x1,y1,col=grid,w=1):
    c.setStrokeColor(HexColor(col));c.setLineWidth(w);c.line(x0,y0,x1,y1)
def box(c,x,y,w,h,col):
    c.setFillColor(HexColor(col));c.rect(x,y,w,h,stroke=0,fill=1)
def dot(c,x,y,r,col):
    c.setFillColor(HexColor(col));c.circle(x,y,r,stroke=0,fill=1)
def axes(c,x0,y0,w,h,xlim,ylim,xt,yt,xlab,ylab):
    X=lambda a:x0+(a-xlim[0])*w/(xlim[1]-xlim[0])
    Y=lambda a:y0+(a-ylim[0])*h/(ylim[1]-ylim[0])
    for t in yt:
        line(c,x0,Y(t),x0+w,Y(t))
        txt(c,x0-8,Y(t)-4,t,11,muted,'r')
    for t in xt:
        txt(c,X(t),y0-16,t,11,muted,'m')
    line(c,x0,y0,x0+w,y0,muted)
    txt(c,x0+w/2,y0-36,xlab,12,ink,'m',True)
    txt(c,x0,y0+h+10,ylab,12,ink,'l',True)
    return X,Y
name='01_coverage'
c=start(name,220)
txt(c,6,200,'Phylum',13,ink,'l',True)
txt(c,147,200,'Both traits available',13,ink,'l',True)
txt(c,627,200,'Paired / listed',13,ink,'r',True)
for i,k in enumerate(major.phylum):
    yy=174-i*26; q=counts.loc[k]
    txt(c,6,yy,k)
    box(c,147,yy-1,288,11,grid)
    box(c,147,yy-1,288*q.fraction,11,teal)
    txt(c,446,yy,f'{q.fraction:.1%}',12,teal,'l',True)
    txt(c,627,yy,f'{q.paired:,.0f} / {q.total:,.0f}',12,ink,'r')
end(c,name)

# %% 两项性状的边际分布
def hist(c,values,edges,x0,w,h,xt,label,color,yt,top):
    fr,_=np.histogram(values,bins=edges)
    assert fr.sum()==len(values)
    X,Y=axes(c,x0,46,w,h,[edges[0],edges[-1]],[0,top],xt,yt,label,'Count')
    for a,b,n in zip(edges[:-1],edges[1:],fr):
        box(c,X(a)+.5,46,X(b)-X(a)-1,Y(n)-46,color)
    return X,Y
name='02_distributions'
c=start(name,238)
for vals,edges,left,xt,label,col in [
    (x,np.arange(0,17.1,.5),42,[0,4,8,12,16],'Genome size (Mb)',teal),
    (y,np.arange(10,80.1,2),365,[10,30,50,70],'GC content (%)',blue)]:
    top=int(np.ceil(np.histogram(vals,edges)[0].max()/100))*100
    X,Y=hist(c,vals,edges,left,254,157,xt,label,col,list(range(0,top+1,100)),top)
    med=np.median(vals)
    line(c,X(med),46,X(med),203,rust,1.7)
    txt(c,left+250,213,f'Median {med:.2f}',12,rust,'r',True)
end(c,name)

# %% 总体散点图与十分位组均值
name='03_pooled'
c=start(name,326)
X,Y=axes(c,40,45,583,243,[0,16.5],[10,80],range(0,17,2),range(10,81,10),
         'Genome size (Mb)','GC content (%)')
c.saveState()
c.setFillAlpha(.28)
for a,b in zip(x,y):
    dot(c,X(a),Y(b),1.65,teal)
c.restoreState()
stop=(80-pooled['intercept'])/pooled['slope']
line(c,X(0),Y(pooled['intercept']),X(stop),Y(80),ink,2)
for row in bins.itertuples():
    dot(c,X(row.mean_mb),Y(row.mean_gc),5,'#FFFFFF')
    dot(c,X(row.mean_mb),Y(row.mean_gc),3.7,rust)
line(c,350,304,380,304,ink,2)
txt(c,387,300,'OLS fit',12)
dot(c,464,304,4,rust)
txt(c,475,300,'Decile means',12)
end(c,name)

# %% 各门的 Pearson 相关及区间
name='04_phyla'
c=start(name,262)
X=lambda v:187+(v+.5)*262/1.3
for t in [-.4,-.2,0,.2,.4,.6,.8]:
    line(c,X(t),36,X(t),226,muted if t==0 else grid)
    txt(c,X(t),20,f'{t:g}',11,muted,'m')
for a,t,al in [(5,'Phylum','l'),(172,'n','r'),(320,'Pearson r','m'),(633,'r   [95% interval]','r')]:
    txt(c,a,239,t,13,ink,al,True)
for i,q in enumerate(major.itertuples()):
    yy=211-27*i
    col=teal if q.r_lo>0 else rust
    txt(c,5,yy-4,q.phylum);txt(c,172,yy-4,f'{q.n:,}',12,muted,'r')
    line(c,X(q.r_lo),yy,X(q.r_hi),yy,col,2)
    dot(c,X(q.r),yy,4.5,col)
    txt(c,633,yy-4,f'{q.r:.3f}   [{q.r_lo:.3f}, {q.r_hi:.3f}]',12,ink,'r')
end(c,name)

# %% 三种比较尺度使用同一批物种
name='05_levels'
c=start(name,172)
txt(c,5,147,'Comparison',13,ink,'l',True)
for j,(key,title,M) in enumerate([('r','Pearson r',.6),('slope','Slope (pp per Mb)',4)]):
    left=145+j*254
    txt(c,left,147,title,13,ink,'l',True)
    for i,q in enumerate(summary.tail(3).to_dict('records')):
        yy=111-41*i
        if j==0:
            txt(c,5,yy,['Pooled','Within phyla','Within genera'][i],13)
        w=q[key]*183/M
        box(c,left,yy-3,183,16,grid)
        box(c,left,yy-3,w,16,[blue,teal,rust][i])
        txt(c,left+192,yy,f"{q[key]:.3f}",12,ink,'l',True)
end(c,name)

# %% 敏感性分析：改变权重与属内重抽
name='06_resampling'
c=start(name,236)
for vals,left,xt,lab,col,ref in [
    (single,41,[.41,.42,.43,.44,.45],'One species per genus: r',teal,np.median(single)),
    (gr,366,[-.1,0,.1,.2],'Within genera: r',blue,0)]:
    low,high=min(vals.min(),min(xt)),max(vals.max(),max(xt))
    edges=np.linspace(low-.001,high+.001,32)
    top=int(np.ceil(np.histogram(vals,edges)[0].max()/100))*100
    X,Y=hist(c,vals,edges,left,252,154,xt,lab,col,list(range(0,top+1,100)),top)
    line(c,X(ref),46,X(ref),200,rust,1.6)
    txt(c,left+248,210,'Median' if left==41 else 'Zero',12,rust,'r',True)
end(c,name)

