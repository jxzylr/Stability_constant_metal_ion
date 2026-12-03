"""Print the live state of each calculated or pending species."""
import csv,json
from pathlib import Path
from collections import Counter
root=Path(__file__).resolve().parent
rows=list(csv.DictReader((root/'coverage.csv').open()))
names={r['job']:r['ligand_name'] for r in rows if r['status']=='seed_ready'}
items=[]
for key,name in names.items():
    p=root/'jobs'/key
    status='seed_ready'; accepted=''; energies=''
    if (p/'summary.json').exists():
        data=json.loads((p/'summary.json').read_text())
        accepted=data['accepted']
        status='complete' if accepted else 'no_valid_frames'
        energies=json.dumps(data['lowest_Eh_by_water_count'])
    elif (p/'failure.txt').exists():status='failed'
    elif (p/'stopped.txt').exists():status='interrupted'
    elif (p/'run.lock').exists() or (p/'crest.log').exists():status='started'
    items.append([key,name,status,accepted,energies])
with (root/'job_status.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['job','ligand_name','status','accepted_frames','lowest_Eh_by_water_count']);w.writerows(items)
print(Counter(r[2] for r in items))
