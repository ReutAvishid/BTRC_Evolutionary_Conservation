from pathlib import Path
import zipfile, pandas as pd, hashlib, json, collections, html, re
from PIL import Image, ImageDraw, ImageFont
R=Path(__file__).resolve().parent.parent
O=Path(__file__).resolve().parent
z=zipfile.ZipFile(R/'inputs/BTRC_orthology_results.zip')
def fasta(txt):
 d={};k=None
 for l in txt.splitlines():
  if l.startswith('>'):k=l[1:].split()[0];d[k]=''
  else:d[k]+=l.strip().upper()
 return d
seq=fasta(z.read('BTRC_orthology/WD40_alignment.fasta').decode())
audit=pd.read_csv(z.open('BTRC_orthology/region_audit.csv')).set_index('scan_id')
a=pd.read_csv(zipfile.ZipFile(R/'inputs/BTRC_structural_dataset_results.zip').open('selection_audit.csv'),low_memory=False)
refrow=a.loc[a.accession.eq('Q9Y297')].iloc[0]
a=a.loc[a.study_group.eq('A')].copy()
assert len(a)==130 and a.accession.is_unique and a.scan_id.nunique()==105
assert all(hashlib.sha256(r.sequence.encode()).hexdigest()==r.sequence_hash for r in a.itertuples())
assert all(seq[r.scan_id].replace('-','')==r.sequence[int(audit.loc[r.scan_id,'start'])-1:int(audit.loc[r.scan_id,'end'])] for r in a.itertuples())
ref=seq['S000002'];start=int(audit.loc['S000002','start']);end=int(audit.loc['S000002','end']);assert ref.replace('-','')==refrow.sequence[start-1:end]
mapping=pd.read_csv(R/'deliver/residue_mapping.csv').sort_values('BTRC_position')
assert len(mapping)==23
p=start-1;pos={};colpos={}
for i,c in enumerate(ref):
 if c!='-':p+=1;pos[p]=i;colpos[i]=p
assert p==end
pocket=list(mapping.BTRC_position); pc=[pos[i] for i in pocket];refp=''.join(ref[i] for i in pc)
assert refp==''.join(mapping.BTRC_aa)
assert refrow.sequence[start-1:end]==ref.replace('-','')
a['pocket']=a.scan_id.map(lambda k:''.join(seq[k][i] for i in pc))
a['exact']=a.pocket.map(lambda s:sum(x==y for x,y in zip(s,refp)))
a['gaps']=a.pocket.str.count('-')
a['substitutions']=23-a.exact-a.gaps
a['identity_observed_pct']=100*a.exact/(23-a.gaps)
a['identity_all23_pct']=100*a.exact/23
a['region_exact']=a.scan_id.map(lambda k:sum(seq[k][i]==ref[i] for i in pos.values()))
a['region_gaps']=a.scan_id.map(lambda k:sum(seq[k][i]=='-' for i in pos.values()))
a['region_identity_observed_pct']=100*a.region_exact/(len(pos)-a.region_gaps)
a['region_identity_all348_pct']=100*a.region_exact/len(pos)
a=a.sort_values(['exact','gaps','species','accession'],ascending=[False,True,True,True])
# remove only all-gap columns within selected set + reference; preserves original MSA.
ks=set(a.scan_id)|{'S000002'}
cols=[i for i in range(len(ref)) if any(seq[k][i]!='-' for k in ks)]
assert len(cols)==393 and sum(ref[i]=='-' for i in cols)==45
def writefa(path,rows,selected):
 with open(path,'w') as f:
  for name,k in rows:
   s=''.join(seq[k][i] for i in selected)
   f.write('>'+name+'\n'+'\n'.join(s[i:i+80] for i in range(0,len(s),80))+'\n')
rows=[('Q9Y297_Homo_sapiens_reference','S000002')]+[(r.accession+'_'+r.species.replace(' ','_')+'_'+r.scan_id,r.scan_id) for r in a.itertuples()]
writefa(O/'Group_A_WD40_alignment.fasta',rows,cols)
writefa(O/'Group_A_contact_sites_only.fasta',rows,pc)
# group A ConSurf subset validate agreement for corresponding existing alignment records
c=zipfile.ZipFile(R/'inputs/BTRC_ConSurf_inputs_results.zip'); cm=pd.read_csv(c.open('A/membership.csv')); ca=fasta(c.read('A/alignment.fasta').decode()); cr=pd.read_csv(c.open('A/reference_columns.csv')).dropna(subset=['reference_position']).set_index('reference_position')
for r in cm.itertuples():
 assert ''.join(ca[r.alignment_id][int(cr.loc[p,'alignment_column'])-1] for p in pocket)==''.join(seq[r.scan_id][pos[p]] for p in pocket)
cgrade=pd.read_csv(R/'deliver/pocket_consurf_long.csv');cgrade=cgrade[cgrade.dataset=='A'].set_index('BTRC_position')
# individual sites and group aggregated metrics
subs=[];sites=[]
classes=pd.read_csv(R/'physchem/amino_acid_property_definitions.csv').set_index('aa').chemical_class.to_dict()
for j,p in enumerate(pocket):
 aa=refp[j];cnt=collections.Counter(s[j] for s in a.pocket);uc=collections.Counter(s[j] for s in a.drop_duplicates('scan_id').pocket)
 sites.append(dict(BTRC_position=int(p),PDB_1P22_position=int(mapping.iloc[j].pdb_position),reference_aa=aa,records=130,identical=cnt[aa],gaps=cnt['-'],substitutions=130-cnt[aa]-cnt['-'],observed_identity_pct=100*cnt[aa]/(130-cnt['-']),unique_sequences=105,unique_identical=uc[aa],unique_gaps=uc['-'],unique_substitutions=105-uc[aa]-uc['-'],residue_counts=';'.join(f'{k}:{v}' for k,v in sorted(cnt.items())),ConSurf_A_grade=int(cgrade.loc[p,'grade']),ConSurf_A_low_confidence=bool(cgrade.loc[p,'low_confidence'])))
 for r in a.itertuples():
  v=r.pocket[j]
  if v!=aa:subs.append(dict(species=r.species,accession=r.accession,scan_id=r.scan_id,BTRC_position=int(p),reference_aa=aa,aligned_aa=v,difference_type='gap' if v=='-' else ('same_chemical_class' if classes.get(v)==classes.get(aa) else 'different_chemical_class')))
pd.DataFrame(sites).to_csv(O/'Group_A_residue_summary.csv',index=False)
pd.DataFrame(subs).to_csv(O/'Group_A_differences.csv',index=False)
display=a[['accession','species','taxid','scan_id','sequence_hash','selection_status','representative','pocket','exact','gaps','substitutions','identity_observed_pct','identity_all23_pct','region_exact','region_gaps','region_identity_observed_pct','region_identity_all348_pct']].copy()
for i,p in enumerate(pocket):display[f'{refp[i]}{p}']=a.pocket.str[i]
display.to_csv(O/'Group_A_all_records.csv',index=False)
# structural mapping comparison for records whose exact model key is present
tm=pd.read_csv(R/'extended/results/residue_level_mapping_all.csv')
qa=[]
for r in a.itertuples():
 t=tm[tm.sequence_key.eq(r.sequence_key)].sort_values('pdb_position')
 if len(t)==23:
  assert list(t.pdb_position)==list(mapping.pdb_position)
  prior=''.join(t.prior_aa.fillna('-'));struct=''.join(t.struct_aa.fillna('-'))
  qa.append({'accession':r.accession,'species':r.species,'scan_id':r.scan_id,'model_sequence_key':r.sequence_key,'MSA_contact_sites':r.pocket,'prior_contact_sites':prior,'TM_align_contact_sites':struct,'MSA_vs_prior_letter_agreement':sum(x==y for x,y in zip(r.pocket,prior)),'MSA_vs_TM_align_letter_agreement':sum(x==y for x,y in zip(r.pocket,struct)),'mapping_QC':t.mapping_QC.iloc[0]})
pd.DataFrame(qa).to_csv(O/'Group_A_structure_mapping_crosscheck.csv',index=False)
# main PNG figure and full all-records figure
FONT='/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'; BOLD='/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'; MONO='/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf'
def font(size,b=False,mono=False):return ImageFont.truetype(MONO if mono else BOLD if b else FONT,size)
INK='#17334A'; SUB='#526B79'; TEAL='#D8EEE8'; YELL='#FBE6A5'; RED='#F6C8B8'; GAP='#E1E6EA'; BACK='#F8FAFB'; DARK='#126A6A'
def cellcolor(v,r):
 if v==r:return TEAL
 if v=='-':return GAP
 return YELL if classes.get(v)==classes.get(r) else RED
def figure(path,allrows=False):
 W=1900; left=545; cw=42; rowh=33 if allrows else 49
 if allrows:
  data=[(r.species,r.accession,r.pocket,r.exact,r.gaps,r.substitutions) for r in a.itertuples()]
 else:
  data=[('All 23 sites identical','122 records',refp,23,0,0)]+[(r.species,r.accession,r.pocket,r.exact,r.gaps,r.substitutions) for r in a[a.exact.lt(23)].itertuples()]
 H=300+(len(data)+1)*rowh+153
 im=Image.new('RGB',(W,H),BACK);d=ImageDraw.Draw(im)
 def t(x,y,s,n=26,col=INK,b=False,anchor='lm',mono=False): d.text((x,y),str(s),font=font(n,b,mono),fill=col,anchor=anchor)
 d.rectangle((0,0,W,9),fill=DARK)
 t(40,49,'Group A | β-TrCP contact-site sequence alignment',40,INK,True)
 t(40,96,'130 records • 105 unique full-length sequences • 105 taxa • human BTRC Q9Y297 reference',24,SUB)
 t(40,143,'23 non-contiguous residues contacting the substrate in 1P22 chain A (≤4.5 Å)',24,SUB)
 t(40,191,'Species / accession',22,INK,True)
 t(left,191,'Human BTRC residue number',22,INK,True)
 for j,p in enumerate(pocket):
  x=left+cw*j+cw/2
  t(x,235,p,17,INK,True,'mm')
 for x,v in [(1580,'Match'),(1695,'Subst.'),(1810,'Gaps')]:t(x,235,v,18,INK,True,'mm')
 def drawrow(i,row,reference=False):
  species,acc,pattern,exact,gaps,subs=row;y=266+i*rowh
  d.rectangle((30,y,1870,y+rowh-2),fill='#F0F5F7' if reference or i%2==0 else '#FFFFFF')
  n=19 if allrows else 22
  while d.textlength(species,font=font(n,reference))>300: n-=1
  t(40,y+rowh/2,species,n,INK,reference)
  t(430,y+rowh/2,acc,18 if allrows else 20,SUB,False,'mm')
  for j,v in enumerate(pattern):
   x=left+cw*j;d.rounded_rectangle((x+2,y+3,x+cw-2,y+rowh-5),radius=4,fill='#A6D6CF' if reference else cellcolor(v,refp[j]))
   t(x+cw/2,y+rowh/2,v,19 if allrows else 23,INK,True,'mm',True)
  t(1580,y+rowh/2,f'{exact}/23',18 if allrows else 22,DARK,True,'mm');t(1695,y+rowh/2,subs,19,INK,False,'mm');t(1810,y+rowh/2,gaps,19,INK,False,'mm')
 drawrow(0,('Homo sapiens','Q9Y297 (ref.)',refp,23,0,0),True)
 for i,row in enumerate(data,1):drawrow(i,row)
 y=266+(len(data)+1)*rowh+25
 # color legend
 for x,col,label in [(40,TEAL,'Identical'),(300,YELL,'Same chemical class'),(690,RED,'Different chemical class'),(1130,GAP,'Alignment gap')]:
  d.rounded_rectangle((x,y,x+31,y+27),radius=4,fill=col);t(x+44,y+14,label,22,INK)
 t(40,y+64,'Source: original MAFFT WD40 alignment; reference labels use full-length Q9Y297 numbering.',22,SUB)
 t(40,y+99,'Gaps indicate alignment uncertainty or absent positions, not confirmed biological deletions.',22,SUB)
 if not allrows:t(40,y+135,'122 identical records are collapsed into one row; the eight remaining records are shown individually.',21,SUB)
 im.save(path,dpi=(300,300))
figure(O/'Group_A_contact_alignment_summary.png')
figure(O/'Group_A_contact_alignment_all_130.png',True)
# HTML full actual MSA in 7 blocks, sticky first column + headings. each block 65 cols, includes retained ref-gap columns.
def esc(x):return html.escape(str(x))
styles='''body{background:#f5f8fa;color:#17334a;font:14px Arial;margin:24px} h1{font-size:24px} h2{margin:30px 0 7px} .wrap{overflow:auto;max-height:650px;border:1px solid #ccdbe1;background:white}table{border-collapse:separate;border-spacing:0;font:13px "DejaVu Sans Mono",monospace;white-space:nowrap}td,th{min-width:22px;text-align:center;height:21px;border-right:1px solid #fff;border-bottom:1px solid #fff;padding:0 2px}th{position:sticky;top:0;background:#e3edf2;z-index:2;font-size:10px} .label{position:sticky;left:0;z-index:1;background:#edf3f6;text-align:left;min-width:350px;font:12px Arial;padding-left:6px} th.label{z-index:3} .id{background:#d8eee8}.same{background:#fbe6a5}.diff{background:#f6c8b8}.gap{background:#e1e6ea}.ins{background:#e9e1f1}.contact{border-left:2px solid #115d67;border-right:2px solid #115d67}.ref{font-weight:bold}.legend span{padding:6px;margin-right:6px} .note{max-width:1600px;line-height:1.5}'''
body=['<!doctype html><html><meta charset="utf-8"><title>Group A WD40 multiple sequence alignment</title><style>'+styles+'</style><h1>Group A – multiple sequence alignment</h1><p class="note">Human BTRC Q9Y297, residues 258–605 (348 reference positions), original MAFFT alignment restricted to group A (393 columns including 45 columns with reference gaps). 130 records, 105 unique full-length sequences. Reference row added separately. No realignment; only columns that are gaps in every displayed sequence were removed. The 23 contact positions are outlined in dark teal. Each panel is a consecutive block of the original alignment. Scroll vertically to see every record and horizontally if needed.</p><div class="legend"><span class="id">Identical</span><span class="same">Same chemical class</span><span class="diff">Different chemical class</span><span class="gap">Gap</span><span class="ins">Residue in reference-gap column</span></div>']
rowlabels=[('Homo sapiens | Q9Y297 (reference)','S000002')]+[(r.species+' | '+r.accession,r.scan_id) for r in a.itertuples()]
for j in range(0,len(cols),65):
 block=cols[j:j+65];body.append(f'<h2>Alignment columns {j+1}–{j+len(block)}</h2><div class="wrap"><table><thead><tr><th class="label">Species | accession</th>')
 for i in block:body.append(f'<th class="{"contact" if i in pc else ""}" title="Original MAFFT column {i+1}">{colpos.get(i,"–")}</th>')
 body.append('</tr></thead><tbody>')
 for k,(lab,scan) in enumerate(rowlabels):
  body.append(f'<tr><td class="label {"ref" if k==0 else ""}">{esc(lab)}</td>')
  for i in block:
   aa=seq[scan][i];ra=ref[i]
   cc='gap' if aa=='-' else 'ins' if ra=='-' else 'id' if aa==ra else 'same' if classes.get(aa)==classes.get(ra) else 'diff'
   body.append(f'<td class="{cc} {"contact" if i in pc else ""}">{esc(aa)}</td>')
  body.append('</tr>')
 body.append('</tbody></table></div>')
body.append('</html>');(O/'Group_A_full_WD40_alignment.html').write_text(''.join(body))
qc={'records':len(a),'unique_full_length_sequences':a.scan_id.nunique(),'taxids':a.taxid.nunique(),'complete_contact_match_records':int(a.exact.eq(23).sum()),'complete_contact_match_unique':int(a.drop_duplicates('scan_id').exact.eq(23).sum()),'contact_identity_total':int(a.exact.sum()),'contact_substitutions_total':int(a.substitutions.sum()),'contact_gaps_total':int(a.gaps.sum()),'contact_cells':int(len(a)*23),'exact_observed_pct':100*a.exact.sum()/(len(a)*23-a.gaps.sum()),'fully_invariant_no_gaps_sites':sum(x['identical']==130 for x in sites),'sites_with_substitutions':[x['BTRC_position'] for x in sites if x['substitutions']],'sites_with_gaps':[x['BTRC_position'] for x in sites if x['gaps']],'reference_range':[start,end],'original_msa_columns':len(ref),'retained_msa_columns':len(cols),'reference_gap_columns':sum(ref[i]=='-' for i in cols),'ConSurf_membership_verified':len(cm),'ConSurf_unique_alignment_rows':len(ca),'structure_mapping_rows_compared':len(qa),'structure_MSA_all23_letter_agree':sum(x['MSA_vs_TM_align_letter_agreement']==23 for x in qa),'all_records_ungapped_MSA_matched_input_sequences':True}
(O/'QC.json').write_text(json.dumps(qc,indent=2)); print(json.dumps(qc,indent=2))
