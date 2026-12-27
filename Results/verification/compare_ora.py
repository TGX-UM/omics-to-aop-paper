"""Cell-by-cell comparison of the independent ORA recomputation against the tool."""
import json
import os

PAPER = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
VER = f'{PAPER}/Results/verification'
BATCH = f'{PAPER}/Results/batches'

mine = json.load(open(f'{VER}/recomputed_ora.json'))

TOL = 5e-4  # "agreement to 4 decimals"

rows = []
for tag in ['B1', 'B2', 'B3', 'B4']:
    tool = json.load(open(f'{BATCH}/{tag}/per_condition_tables.json'))
    for cond, table in tool.items():
        tool_rows = {r['KE ID']: r for r in table['rows']}
        my_rows = {r['KE']: r for r in mine[tag][cond]}
        if set(tool_rows) != set(my_rows):
            rows.append({'run': tag, 'cond': cond, 'ke': '-',
                         'field': 'TESTED-KE-SET',
                         'tool': sorted(tool_rows), 'mine': sorted(my_rows)})
            continue
        for ke, tr in tool_rows.items():
            mr = my_rows[ke]
            checks = [
                ('measured', int(tr['KE Gene Count']), mr['measured'], 0),
                ('overlap', int(tr['# Overlap']), mr['overlap'], 0),
                ('sig_in_KE', int(tr['Sig in KE']), mr['overlap'], 0),
                ('non_sig_in_KE', int(tr['Non-sig in KE']),
                 mr['measured'] - mr['overlap'], 0),
                ('FDR', float(tr['FDR']), mr['FDR'], TOL),
                ('FDR_dep', float(tr['FDR (depletion)']), mr['FDR_dep'], TOL),
            ]
            for field, t, m, tol in checks:
                if abs(t - m) > tol:
                    rows.append({'run': tag, 'cond': cond, 'ke': ke,
                                 'field': field, 'tool': t, 'mine': m})

n_cells = sum(len(json.load(open(f'{BATCH}/{t}/per_condition_tables.json'))[c]['rows'])
              for t in ['B1', 'B2', 'B3', 'B4']
              for c in json.load(open(f'{BATCH}/{t}/per_condition_tables.json')))
print(f'{n_cells} KE x condition cells compared across B1-B4')
print(f'{len(rows)} disagreements')
for r in rows:
    print(r)
json.dump(rows, open(f'{VER}/ora_disagreements.json', 'w'), indent=1)
