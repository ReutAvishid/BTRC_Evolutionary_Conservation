from pathlib import Path
import re,json
P=Path('gene_tree_validation'); A=Path('gene_tree_v2')
def readfa(p):return {x.splitlines()[0].split()[0]:''.join(x.splitlines()[1:]) for x in p.read_text().split('>')[1:]}
def writefa(p,d):p.write_text(''.join(f'>{k}\n{v}\n' for k,v in d.items()))
d=readfa(A/'WD40_gene_tree_alignment.fasta')
failed=set(re.findall(r'^\s*\d+\s+(\S+)\s+[\d.]+%\s+failed', (A/'run.log').read_text(),re.M))
low={k for k,v in d.items() if (len(v)-v.count('-'))/len(v)<.8}
anchors={'HUMAN_BTRC','HUMAN_FBXW11','MOUSE_BTRC','MOUSE_FBXW11','OUT_FBXW7'}
removed=(failed|low)-anchors
assert not ((failed|low)&anchors), (failed|low)&anchors
writefa(P/'QC_filtered.fasta',{k:v for k,v in d.items() if k not in removed})
writefa(P/'no_outgroup.fasta',{k:v for k,v in d.items() if k!='OUT_FBXW7'})
cols=[i for i in range(len(next(iter(d.values())))) if sum(v[i] not in '-?X' for v in d.values())/len(d)>=.95]
writefa(P/'high_occupancy_columns.fasta',{k:''.join(v[i] for i in cols) for k,v in d.items()})
(P/'sensitivity_input_QC.json').write_text(json.dumps({'tips':len(d),'failed_composition_tips':sorted(failed),'low_occupancy_tips':sorted(low),'removed_tips':sorted(removed),'filtered_tip_count':len(d)-len(removed),'high_occupancy_columns':len(cols),'column_rule':'>=95% non-gap/unknown'},indent=2))
print('QC exclusions:',len(removed),'high occupancy columns:',len(cols))
