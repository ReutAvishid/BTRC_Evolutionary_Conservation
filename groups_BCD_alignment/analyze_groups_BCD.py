from pathlib import Path
import pandas as pd, numpy as np, zipfile, json, hashlib, collections, html, re
from PIL import Image, ImageDraw, ImageFont
R=Path(__file__).resolve().parent.parent; O=Path(__file__).resolve().parent
def fastas(txt):
    d={}
    for l in txt.splitlines():
        if l.startswith('>'):k=l[1:].split()[0];d[k]=''
        else:d[k]+=l.strip().upper()
    return d
z=zipfile.ZipFile(R/'inputs/BTRC_orthology_results.zip')
seq=fastas(z.read('BTRC_orthology/WD40_alignment.fasta').decode())
region=pd.read_csv(z.open('BTRC_orthology/region_audit.csv')).set_index('scan_id')
a=pd.read_csv(zipfile.ZipFile(R/'inputs/BTRC_structural_dataset_results.zip').open('selection_audit.csv'),low_memory=False)
m=pd.read_csv(R/'deliver/residue_mapping.csv').sort_values('BTRC_position')
prop=pd.read_csv(R/'physchem/amino_acid_property_definitions.csv').set_index('aa').chemical_class.to_dict()
AA=set(prop); ref=seq['S000002']; start=int(region.loc['S000002','start']); end=int(region.loc['S000002','end'])
def positions(s,start):
    p=start-1;d={}
    for j,v in enumerate(s):
        if v!='-':p+=1;d[p]=j
    return d
pos=positions(ref,start); pcol={v:k for k,v in pos.items()}; colsref=list(pos.values())
pocket=m.BTRC_position.tolist(); pc=[pos[p] for p in pocket]; rp=''.join(ref[i] for i in pc)
assert len(pc)==23 and rp==''.join(m.BTRC_aa) and len(pos)==348
assert ref.replace('-','')==a.loc[a.accession.eq('Q9Y297'),'sequence'].iloc[0][start-1:end]
dref=seq['S000004']; dpos=positions(dref,int(region.loc['S000004','start']));dpc=[dpos[p] for p in m.FBXW11_position]
assert dpc==pc and ''.join(dref[i] for i in dpc)==rp==''.join(m.FBXW11_aa)
assert dref.replace('-','')==a.loc[a.accession.eq('Q9UKB1'),'sequence'].iloc[0][int(region.loc['S000004','start'])-1:int(region.loc['S000004','end'])]
tm=pd.read_csv(R/'extended/results/residue_level_mapping_all.csv'); tmsets={k:v.sort_values('pdb_position') for k,v in tm.groupby('sequence_key')}
consurf=zipfile.ZipFile(R/'inputs/BTRC_ConSurf_inputs_results.zip'); cg=pd.read_csv(R/'deliver/pocket_consurf_long.csv')
F='/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf';B='/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf';M='/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf'
def font(n,b=False,mono=False):return ImageFont.truetype(M if mono else B if b else F,n)
INK='#17334A'; SUB='#526B79'; TEAL='#D8EEE8'; DARK='#126A6A'; YELL='#FBE6A5'; RED='#F6C8B8'; GAP='#E1E6EA'; UNKNOWN='#E7DDF1'; BACK='#F8FAFB'; BLUE='#346C9A'
def kind(v,r):
    if v=='-':return 'gap'
    if v not in AA:return 'unknown'
    if v==r:return 'identical'
    return 'same_class' if prop[v]==prop[r] else 'different_class'
COL={'identical':TEAL,'same_class':YELL,'different_class':RED,'gap':GAP,'unknown':UNKNOWN}
def metrics(s,r):
    c=collections.Counter(kind(v,w) for v,w in zip(s,r))
    return [c[x] for x in ['identical','same_class','different_class','gap','unknown']]
def build_records(g):
    x=a[a.study_group.eq(g)].copy()
    assert x.candidate_id.is_unique
    assert all(hashlib.sha256(t.sequence.encode()).hexdigest()==t.sequence_hash for t in x.itertuples())
    assert all(seq[t.scan_id].replace('-','')==t.sequence[int(region.loc[t.scan_id,'start'])-1:int(region.loc[t.scan_id,'end'])] for t in x.itertuples())
    assert x.groupby('sequence_hash').scan_id.nunique().eq(1).all() and x.groupby('scan_id').sequence_hash.nunique().eq(1).all()
    x['pocket']=x.scan_id.map(lambda k:''.join(seq[k][i] for i in pc))
    x[['exact','same_class','different_class','gaps','unknown']]=pd.DataFrame(x.pocket.map(lambda s:metrics(s,rp)).tolist(),index=x.index)
    x['substitutions']=x.same_class+x.different_class
    x['identity_observed_pct']=100*x.exact/(23-x.gaps-x.unknown)
    x['identity_all23_pct']=100*x.exact/23
    regref=''.join(ref[i] for i in colsref)
    x[['region_exact','region_same_class','region_different_class','region_gaps','region_unknown']]=pd.DataFrame(x.scan_id.map(lambda k:metrics(''.join(seq[k][i] for i in colsref),regref)).tolist(),index=x.index)
    x['region_identity_observed_pct']=100*x.region_exact/(348-x.region_gaps-x.region_unknown)
    if g=='D':
        dcs=list(dpos.values());drr=''.join(dref[i] for i in dcs)
        x[['FBXW11_region_exact','FBXW11_region_same_class','FBXW11_region_different_class','FBXW11_region_gaps','FBXW11_region_unknown']]=pd.DataFrame(x.scan_id.map(lambda k:metrics(''.join(seq[k][i] for i in dcs),drr)).tolist(),index=x.index)
        x['FBXW11_region_identity_observed_pct']=100*x.FBXW11_region_exact/(len(dcs)-x.FBXW11_region_gaps-x.FBXW11_region_unknown)
    x=x.sort_values(['exact','gaps','unknown','species','accession','candidate_id'],ascending=[False,True,True,True,True,True])
    return x
def stats(x):
    n=len(x); total=23*n; obs=total-x.gaps.sum()-x.unknown.sum()
    q=dict(records=n,unique_sequences=int(x.scan_id.nunique()),taxids=int(x.taxid.nunique()),unique_accessions=int(x.accession.nunique()),exact23=int(x.exact.eq(23).sum()),exact23_pct=100*x.exact.eq(23).mean(),identical=int(x.exact.sum()),substitutions=int(x.substitutions.sum()),same_class_substitutions=int(x.same_class.sum()),different_class_substitutions=int(x.different_class.sum()),gaps=int(x.gaps.sum()),unknown=int(x.unknown.sum()),identity_observed_pct=100*x.exact.sum()/obs,identity_all23_pct=100*x.exact.sum()/total,region_identity_observed_pct=100*x.region_exact.sum()/(348*n-x.region_gaps.sum()-x.region_unknown.sum()),region_gaps=int(x.region_gaps.sum()),region_unknown=int(x.region_unknown.sum()),patterns=int(x.pocket.nunique()),contact_same_class_pct=100*(x.exact+x.same_class).sum()/obs,fully_invariant_n=sum(x.pocket.str[j].eq(rp[j]).all() for j in range(23)))
    assert q['identical']+q['substitutions']+q['gaps']+q['unknown']==total
    if 'FBXW11_region_exact' in x:q['FBXW11_region_identity_observed_pct']=100*x.FBXW11_region_exact.sum()/(350*n-x.FBXW11_region_gaps.sum()-x.FBXW11_region_unknown.sum())
    return q
def figure(g,x,pat,dest,full=False):
    W=1900;left=510;cw=43;rowh=37 if full else 47
    pp=pat if full or len(pat)<=15 else pat.head(15)
    H=340+rowh*(len(pp)+1)+180
    im=Image.new('RGB',(W,H),BACK);d=ImageDraw.Draw(im)
    def t(x,y,s,n=24,col=INK,b=False,anchor='lm',mono=False):d.text((x,y),str(s),font=font(n,b,mono),fill=col,anchor=anchor)
    st=stats(x)
    d.rectangle((0,0,W,9),fill=DARK)
    t(40,46,f'Group {g} | β-TrCP contact-site alignment',40,INK,True)
    t(40,96,f'{len(x):,} records • {x.scan_id.nunique():,} unique full-length sequences • {x.taxid.nunique():,} taxa',25,SUB)
    t(40,140,'23 non-contiguous substrate contact residues (1P22:A, ≤4.5 Å); reference: human BTRC Q9Y297',23,SUB)
    t(40,185,f'{st["exact23"]:,} complete matches ({st["exact23_pct"]:.1f}%)  |  {st["patterns"]} distinct patterns  |  {st["identity_observed_pct"]:.2f}% observed identity',24,DARK,True)
    t(40,235,'Pattern / example species',21,INK,True);t(left,235,'BTRC position',22,INK,True)
    for j,p in enumerate(pocket):t(left+cw*j+cw/2,277,p,17,INK,True,'mm')
    for xx,l in [(1560,'Records'),(1680,'Match /23'),(1810,'Gaps / X')]: t(xx,277,l,17,INK,True,'mm')
    def draw(row,species,accession,s,n,first=False):
        y=302+row*rowh
        d.rectangle((28,y,1870,y+rowh-2),fill='#EFF4F6' if row%2==0 else '#FFFFFF')
        ss=20
        while d.textlength(species,font=font(ss,first))>455: ss-=1
        t(40,y+rowh*.33,species,ss,INK,first)
        t(40,y+rowh*.76,accession,15,SUB)
        for j,v in enumerate(s):
            xx=left+cw*j
            d.rounded_rectangle((xx+2,y+3,xx+cw-2,y+rowh-5),radius=4,fill='#A6D6CF' if first else COL[kind(v,rp[j])])
            t(xx+cw/2,y+rowh/2,v,21,INK,True,'mm',True)
        e,sc,dc,gap,x=metrics(s,rp)
        t(1560,y+rowh/2,n,22,DARK,True,'mm')
        t(1680,y+rowh/2,f'{e}/23',20,INK,True,'mm')
        t(1810,y+rowh/2,f'{gap} / {x}',19,INK,False,'mm')
    draw(0,'Homo sapiens','Q9Y297 (reference, not extra count)',rp,'—',True)
    for i,r in enumerate(pp.itertuples(),1):
        if r.pocket==rp:sp='All 23 contact sites identical';ac=f'{r.unique_sequences} unique full-length sequences'
        else:sp=r.example_species;ac=f'{r.example_accession} · example of {r.records} record(s)'
        draw(i,sp,ac,r.pocket,r.records)
    y=302+rowh*(len(pp)+1)+24
    for xx,col,label in [(40,TEAL,'Identical'),(290,YELL,'Same chemical class'),(680,RED,'Different class'),(1000,GAP,'Alignment gap'),(1330,UNKNOWN,'Unknown residue X')]:
        d.rounded_rectangle((xx,y,xx+29,y+26),radius=4,fill=col);t(xx+39,y+13,label,21,INK)
    more=f'All {len(pat)} patterns shown.' if len(pp)==len(pat) else f'{len(pp)} most frequent patterns shown ({int(pp.records.sum()):,}/{len(x):,} records); all {len(pat)} patterns in the full figure and CSV.'
    t(40,y+59,more,22,SUB)
    t(40,y+94,'Patterns combine identical 23-site strings; examples are not a single shared species or sequence.',21,SUB)
    t(40,y+128,'Gaps are not confirmed deletions; X is unknown. Observed identity excludes both gaps and X.',21,SUB)
    im.save(dest,dpi=(300,300))
def writefa(path,rows,cols):
    with open(path,'w') as f:
        for name,k in rows:
            s=''.join(seq[k][i] for i in cols);f.write('>'+name+'\n'+'\n'.join(s[i:i+80] for i in range(0,len(s),80))+'\n')
def viewer(path,g,x,allcols):
    # Self-contained searchable HTML; 50 rows rendered at a time, contact/WD40 views selectable.
    rows=[{'label':'Homo sapiens | Q9Y297 reference','id':'REF','tax':'reference','p':rp,'s':''.join(ref[i] for i in allcols),'e':23,'g':0,'u':0}]
    if g=='D':rows.append({'label':'Homo sapiens | Q9UKB1 FBXW11 anchor','id':'REF2','tax':'reference','p':rp,'s':''.join(dref[i] for i in allcols),'e':23,'g':0,'u':0})
    for r in x.itertuples():
        rows.append({'label':str(r.species)+' | '+(str(r.accession) if pd.notna(r.accession) else 'No accession'),'id':r.candidate_id,'tax':r.group,'p':r.pocket,'s':''.join(seq[r.scan_id][i] for i in allcols),'e':r.exact,'g':r.gaps,'u':r.unknown})
    payload=json.dumps({'rows':rows,'pocket_pos':pocket,'columns':[pcol.get(i,'–') for i in allcols],'contact_cols':[j for j,i in enumerate(allcols) if i in pc],'classes':prop,'reference_rows':2 if g=='D' else 1}).replace('</','<\\/')
    htmltext='''<!doctype html><meta charset="utf-8"><title>Group GROUP | sequence alignment</title><style>
body{font:15px Arial;background:#f4f7f9;color:#17334a;margin:22px}h1{font-size:26px}p{line-height:1.5}button,select,input{font:14px Arial;padding:8px;border:1px solid #91a7b4;border-radius:5px;background:white;color:#17334a} .bar{display:flex;gap:9px;align-items:center;flex-wrap:wrap;margin:14px 0}.wrap{overflow:auto;max-height:70vh;background:white;border:1px solid #d2dde2}table{border-collapse:separate;border-spacing:1px;white-space:nowrap;font:13px monospace}td,th{text-align:center;min-width:23px;padding:3px;height:23px}th{position:sticky;top:0;background:#e2edf2;font-size:11px;z-index:2}.label{position:sticky;left:0;min-width:360px;background:#edf2f5;text-align:left;font:12px Arial;z-index:1}th.label{z-index:3}.identical{background:#d8eee8}.same_class{background:#fbe6a5}.different_class{background:#f6c8b8}.gap{background:#e1e6ea}.unknown{background:#e7ddf1}.insert{background:#d7e2f5}.contact{box-shadow:inset 1px 0 #125c65,inset -1px 0 #125c65}.ref{font-weight:bold}.legend span{padding:4px 8px;margin:3px;display:inline-block}
</style><h1>Group GROUP — sequence alignment</h1><p>Human BTRC Q9Y297 reference. Contact view shows 23 non-contiguous sites; WD40 view shows original alignment (positions 258–605 of BTRC plus insertion columns). Reference row(s) are additional visual anchors; not counted as dataset records. Search species, accession, candidate ID or taxonomic group. Duplicate accessions are retained as separate candidate records.</p><div class="legend"><span class="identical">Identical</span><span class="same_class">Same chemical class</span><span class="different_class">Different class</span><span class="gap">Gap</span><span class="unknown">Unknown X</span><span class="insert">Reference-gap column</span></div><div class="bar"><input id="q" placeholder="Species / accession / record ID"><select id="mode"><option value="p">23 contact sites</option><option value="s">Full WD40 alignment</option></select><label>WD40 block <select id="block"></select></label><button id="prev">Previous 50</button><button id="next">Next 50</button><span id="count"></span></div><div class="wrap"><table id="table"></table></div><script type="application/json" id="data">PAYLOAD</script><script>
const D=JSON.parse(document.getElementById('data').textContent),$=id=>document.getElementById(id);let page=0;const N=50,bs=65;let lastCount=0;
for(let j=0;j<D.columns.length;j+=bs){const op=document.createElement('option');op.value=j;op.textContent=(j+1)+'–'+Math.min(j+bs,D.columns.length);$('block').append(op)}
function kind(v,r){if(v==='-')return'gap';if(!(v in D.classes))return'unknown';if(r==='-')return'insert';if(v===r)return'identical';return D.classes[v]===D.classes[r]?'same_class':'different_class'}
function cell(tr,tag,value,cls=''){const c=document.createElement(tag);c.textContent=value;c.className=cls;tr.append(c)}
function render(){const query=$('q').value.toLowerCase(),mode=$('mode').value,full=mode==='s',offs=full?Number($('block').value):0,positions=full?D.columns.slice(offs,offs+bs):D.pocket_pos;
$('block').disabled=!full;const found=D.rows.slice(D.reference_rows).filter(r=>(r.label+' '+r.id+' '+r.tax).toLowerCase().includes(query));lastCount=found.length;page=Math.max(0,Math.min(page,Math.max(0,Math.ceil(found.length/N)-1)));
const t=$('table');t.replaceChildren();let head=document.createElement('tr');cell(head,'th','Species | accession | Candidate ID','label');positions.forEach((v,i)=>cell(head,'th',v,full&&D.contact_cols.includes(offs+i)?'contact':''));cell(head,'th','Match /23');cell(head,'th','Gaps / X');const thead=document.createElement('thead');thead.append(head);t.append(thead);
const tbody=document.createElement('tbody'),rr=D.rows[0][mode];for(const r of [...D.rows.slice(0,D.reference_rows),...found.slice(page*N,page*N+N)]){const tr=document.createElement('tr');cell(tr,'td',r.label+' | '+r.id,'label'+(r.id.startsWith('REF')?' ref':''));const str=full?r.s.slice(offs,offs+bs):r.p;[...str].forEach((v,i)=>cell(tr,'td',v,kind(v,rr[offs+i])+(full&&D.contact_cols.includes(offs+i)?' contact':'')));cell(tr,'td',r.e+'/23');cell(tr,'td',r.g+' / '+r.u);tbody.append(tr)}t.append(tbody);$('count').textContent=found.length?((page*N+1)+'–'+Math.min(found.length,(page+1)*N)+' of '+found.length+' records'):'No matching records';$('prev').disabled=page===0;$('next').disabled=(page+1)*N>=found.length;}
$('q').oninput=()=>{page=0;render()};$('mode').onchange=render;$('block').onchange=render;$('prev').onclick=()=>{page--;render()};$('next').onclick=()=>{page++;render()};render();
</script>'''.replace('GROUP',g).replace('PAYLOAD',payload)
    path.write_text(htmltext)
allstats=[]; siteall=[]; qc={}
for g in 'ABCD':
    x=build_records(g); u=x.drop_duplicates('scan_id'); st=stats(x); ust=stats(u)
    allstats += [dict(group=g,weighting='records',**st),dict(group=g,weighting='unique_full_length_sequences',**ust)]
    out=O/g;out.mkdir(exist_ok=True)
    sites=[];diff=[]
    for j,p in enumerate(pocket):
        aa=rp[j];cnt=collections.Counter(s[j] for s in x.pocket);uc=collections.Counter(s[j] for s in u.pocket)
        def counts(co):
            r=collections.Counter()
            for v,n in co.items():r[kind(v,aa)]+=n
            return r
        c,uc2=counts(cnt),counts(uc)
        sites.append(dict(group=g,BTRC_position=p,PDB_position=int(m.iloc[j].pdb_position),ref_aa=aa,records=len(x),identical=c['identical'],same_class_substitutions=c['same_class'],different_class_substitutions=c['different_class'],gaps=c['gap'],unknown=c['unknown'],observed_identity_pct=100*c['identical']/(len(x)-c['gap']-c['unknown']) if len(x)>c['gap']+c['unknown'] else np.nan,unique_sequences=len(u),unique_identical=uc2['identical'],unique_same_class_substitutions=uc2['same_class'],unique_different_class_substitutions=uc2['different_class'],unique_gaps=uc2['gap'],unique_unknown=uc2['unknown'],unique_observed_identity_pct=100*uc2['identical']/(len(u)-uc2['gap']-uc2['unknown']) if len(u)>uc2['gap']+uc2['unknown'] else np.nan,counts=';'.join(f'{k}:{v}' for k,v in sorted(cnt.items())),unique_counts=';'.join(f'{k}:{v}' for k,v in sorted(uc.items()))))
        for r in x.itertuples():
            v=r.pocket[j];k=kind(v,aa)
            if k!='identical':diff.append(dict(candidate_id=r.candidate_id,accession=r.accession,species=r.species,taxid=r.taxid,taxonomic_group=r.group,scan_id=r.scan_id,BTRC_position=p,ref_aa=aa,aligned_aa=v,difference_type=k))
    siteall+=sites
    pd.DataFrame(sites).to_csv(out/f'Group_{g}_residue_summary.csv',index=False)
    pd.DataFrame(diff).to_csv(out/f'Group_{g}_differences.csv',index=False)
    pat=[]
    for s,y in x.groupby('pocket',sort=False):
        v=y.iloc[0]
        pat.append(dict(pocket=s,records=len(y),unique_sequences=y.scan_id.nunique(),taxids=y.taxid.nunique(),example_species=v.species,example_accession=v.accession if pd.notna(v.accession) else 'No accession',example_candidate_id=v.candidate_id,exact=int(v.exact),substitutions=int(v.substitutions),gaps=int(v.gaps),unknown=int(v.unknown)))
    pat=pd.DataFrame(pat).sort_values(['records','exact','pocket'],ascending=[False,False,True]);pat.to_csv(out/f'Group_{g}_patterns.csv',index=False)
    assert pat.records.sum()==len(x)
    tax_rows=[]
    for tax,y in x.groupby('group'):
        tax_rows.append(dict(taxonomic_group=tax,**stats(y)))
    pd.DataFrame(tax_rows).to_csv(out/f'Group_{g}_taxonomic_summary.csv',index=False)
    xs=x[['candidate_id','accession','species','taxid','group','scan_id','sequence_hash','selection_status','representative','pocket','exact','same_class','different_class','gaps','unknown','substitutions','identity_observed_pct','identity_all23_pct','region_exact','region_gaps','region_unknown','region_identity_observed_pct']+(['FBXW11_region_identity_observed_pct'] if g=='D' else [])].copy()
    for j,p in enumerate(pocket):xs[f'{rp[j]}{p}']=x.pocket.str[j]
    xs.to_csv(out/f'Group_{g}_all_records.csv',index=False)
    qa=[]
    for r in x.itertuples():
        t=tmsets.get(r.sequence_key)
        if t is not None and len(t)==23:
            assert t.pdb_position.tolist()==m.pdb_position.tolist()
            prior=''.join(t.prior_aa.fillna('-'));struct=''.join(t.struct_aa.fillna('-'))
            qa.append(dict(candidate_id=r.candidate_id,accession=r.accession,species=r.species,sequence_key=r.sequence_key,MSA_contact_sites=r.pocket,prior_contact_sites=prior,TM_align_contact_sites=struct,MSA_vs_prior_letter_agreement=sum(v==w for v,w in zip(r.pocket,prior)),MSA_vs_TM_align_letter_agreement=sum(v==w for v,w in zip(r.pocket,struct)),mapping_QC=t.mapping_QC.iloc[0]))
    pd.DataFrame(qa).to_csv(out/f'Group_{g}_structure_mapping_crosscheck.csv',index=False)
    # For B/C, previous ConSurf runs were cumulative AB/ABC, not stand-alone group estimates.
    dataset={'A':'A','B':'AB','C':'ABC','D':'D'}[g]
    cm=pd.read_csv(consurf.open(f'{dataset}/membership.csv'));ca=fastas(consurf.read(f'{dataset}/alignment.fasta').decode());cr=pd.read_csv(consurf.open(f'{dataset}/reference_columns.csv')).dropna(subset=['reference_position']).set_index('reference_position')
    # D alignment coordinates are FBXW11 full-length positions, not BTRC.
    cpositions=m.FBXW11_position.tolist() if g=='D' else pocket
    relevant=cm[cm.scan_id.isin(set(x.scan_id))]
    con_agree=0
    for r in relevant.itertuples():
        con=''.join(ca[r.alignment_id][int(cr.loc[p,'alignment_column'])-1] for p in cpositions)
        con_agree+=con==''.join(seq[r.scan_id][i] for i in pc)
    csub=cg[cg.dataset.eq(dataset)].copy()
    csub.to_csv(out/f'ConSurf_{dataset}_context_not_group_specific_if_cumulative.csv',index=False)
    keys=set(x.scan_id)|{'S000002'}|({'S000004'} if g=='D' else set())
    allcols=[i for i in range(len(ref)) if any(seq[k][i]!='-' for k in keys)]
    rows=[('Q9Y297_Homo_sapiens_BTRC_reference','S000002')]+([('Q9UKB1_Homo_sapiens_FBXW11_anchor','S000004')] if g=='D' else [])+[(str(r.candidate_id)+'_'+(str(r.accession) if pd.notna(r.accession) else 'NO_ACCESSION')+'_'+str(r.species).replace(' ','_')+'_'+r.scan_id,r.scan_id) for r in x.itertuples()]
    writefa(out/f'Group_{g}_WD40_alignment.fasta',rows,allcols)
    writefa(out/f'Group_{g}_contact_sites_only.fasta',rows,pc)
    viewer(out/f'Group_{g}_alignment_viewer.html',g,x,allcols)
    figure(g,x,pat,out/f'Group_{g}_contact_alignment_summary.png')
    if len(pat)>15:figure(g,x,pat,out/f'Group_{g}_contact_alignment_all_patterns.png',True)
    qc[g]=dict(**st,unique_weighted=ust,ref_positions=[start,end],retained_MSA_columns=len(allcols),reference_gap_columns=sum(ref[i]=='-' for i in allcols),all_source_sequences_exact_verified=True,ConSurf_context_dataset=dataset,ConSurf_context_records_with_matching_scan=len(relevant),ConSurf_context_all23_agree=int(con_agree),structural_records_compared=len(qa),structure_MSA_all23_letter_agree=sum(r['MSA_vs_TM_align_letter_agreement']==23 for r in qa),reference_in_group_records=int(x.accession.eq('Q9Y297').sum()),FBXW11_anchor_in_group_records=int(x.accession.eq('Q9UKB1').sum()))
    (out/'QC.json').write_text(json.dumps(qc[g],indent=2,ensure_ascii=False,default=lambda x:x.item()))
    print(g,'records:',len(x),'patterns:',len(pat),'exact23:',st['exact23'],'obs identity:',st['identity_observed_pct'],'region:',st['region_identity_observed_pct'],'unique obs:',ust['identity_observed_pct'],'gaps:',st['gaps'],'unknown:',st['unknown'],'ConSurf matches',con_agree,'/',len(relevant),flush=True)
S=pd.DataFrame(allstats);S.to_csv(O/'ABCD_sequence_comparison.csv',index=False);V=pd.DataFrame(siteall);V.to_csv(O/'ABCD_residue_comparison.csv',index=False)
(O/'QC_all.json').write_text(json.dumps(qc,indent=2,default=lambda x:x.item()))
# Comparative figure: record counts & unique sequence rates + per-residue identity heatmap.
W,H=1900,1040; im=Image.new('RGB',(W,H),BACK);d=ImageDraw.Draw(im)
def t(x,y,s,n=26,col=INK,b=False,anchor='lm'):d.text((x,y),str(s),font=font(n,b),fill=col,anchor=anchor)
d.rectangle((0,0,W,9),fill=DARK);t(40,50,'β-TrCP | sequence conservation by study group',40,INK,True)
t(40,97,'Same 23 BTRC contact sites; primary comparison equally weights distinct full-length sequences.',24,SUB)
t(40,150,'A  External support   •   B  Tree-supported BTRC candidates   •   C  Unresolved   •   D  FBXW11 paralog',23,SUB)
# paired bars 0-100 standard for each group
x0=370; barw=1050
for i in range(0,101,20):
 xx=x0+barw*i/100;d.line((xx,225,xx,550),fill='#D7E1E5',width=2);t(xx,210,i,18,SUB,False,'mm')
t(40,195,'Observed identity (%)',25,INK,True)
for i,g in enumerate('ABCD'):
 y=250+i*75;r=S[(S.group==g)&(S.weighting=='unique_full_length_sequences')].iloc[0]
 t(40,y+13,f'{g}  (n={r.unique_sequences})',24,INK,True)
 for j,(v,col) in enumerate([(r.identity_observed_pct,'#147E7C'),(r.region_identity_observed_pct,'#83A9C6')]):
  yy=y+j*24;d.rounded_rectangle((x0,yy,x0+barw*v/100,yy+21),radius=4,fill=col);t(x0+barw*v/100+10,yy+10,f'{v:.2f}%',20,INK,True)
 rr=S[(S.group==g)&(S.weighting=='records')].iloc[0]
 t(1610,y+13,f'{int(rr.exact23):,}/{int(rr.records):,}',22,DARK,True,'mm')
 t(1610,y+40,'full match / records',16,SUB,False,'mm')
for xx,col,label in [(40,'#147E7C','23 contact sites'),(370,'#83A9C6','WD40 + flanks (348 ref positions)')]:
 d.rounded_rectangle((xx,574,xx+30,598),radius=4,fill=col);t(xx+42,586,label,21,INK)
t(40,647,'Per-site observed identity — unique full-length sequences',27,INK,True)
left=280;cw=68
for j,p in enumerate(pocket):t(left+j*cw+cw/2,696,f'{rp[j]}{p}',17,INK,True,'mm')
for i,g in enumerate('ABCD'):
 y=726+i*47;t(40,y+20,f'Group {g}',23,INK,True)
 for j,p in enumerate(pocket):
  v=V[(V.group==g)&(V.BTRC_position==p)].iloc[0].unique_observed_identity_pct
  f=0 if pd.isna(v) else v/100; c0=(249,211,180);c1=(170,219,210);col='#%02x%02x%02x'%tuple(round(a+(b-a)*f) for a,b in zip(c0,c1))
  xx=left+j*cw;d.rounded_rectangle((xx+2,y+2,xx+cw-2,y+42),radius=4,fill=col);t(xx+cw/2,y+22,'NA' if pd.isna(v) else f'{v:.0f}',17,INK,True,'mm')
t(40,938,'Observed identity excludes gaps and unknown residues (X); per-site labels rounded to whole %. No phylogenetic correction.',21,SUB)
t(40,980,'C contains unresolved homologs; D is a paralog group. High conservation does not establish an endogenous ligand.',21,SUB)
im.save(O/'ABCD_sequence_conservation_comparison.png',dpi=(300,300))
