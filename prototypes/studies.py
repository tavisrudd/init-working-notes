"""Build the additional experiments from recorded measurements."""
import base64
import csv
import json

from context import SCALE

def render(root,frame,check,links):
    data=root/'measurements'
    wasm=(data/'calculator.wasm').read_bytes()
    rows=[{k:v if k=='method' else float(v) for k,v in row.items()} for row in csv.DictReader(open(data/'summary.csv'))]
    fresh=[{k:v if k=='policy' else float(v) for k,v in row.items()} for row in csv.DictReader(open(data/'gate.csv'))]
    designs={name:[] for name in ['selected','gentler','two-look']}
    for row in csv.DictReader(open(data/'design-check.csv')):
        name=row['schedule'].replace('earlier','two-look')
        designs[name].append(dict(group=row['group'],**{key:float(row[col]) for key,col in zip(
            ['pA','pB','fixed_launch','sequential_launch','mean_per_arm','saved_fraction'],
            ['baseline','treatment','fixed','launch','mean_pairs','saved'])}))
    from statistics import mean
    comparisons={}
    checks=list(csv.DictReader(open(data/'control-check.csv')))
    for panel in ['training','selection','mid','refit','stress']:
        result=[]
        for method,label in [('bayes','Bayesian'),('lr','Signed likelihood root'),('fm','Farrington–Manning')]:
            grid='refit' if panel in ('refit','stress') else 'pooled'
            chosen=[r for r in checks if r['method']==method and r['grid']==grid and
                    (r['split'] in ['training','previous','fresh'] if panel=='selection' else
                     r['split']!='stress' if panel=='refit' else r['split']==panel)]
            rates={r['baseline'] for r in chosen}
            bad=set()
            times=[]
            errors=[]
            for r in chosen:
                gap,win,delta=map(float,(r['gap'],r['launch'],r['delta']))
                if gap in (0,.03) and float(r['baseline'])<=.97:times.append(float(r['expected']))
                if gap==.01:errors.append(win)
                if (gap==.01 and (win>=.05 or delta>0)) or (gap>=.015 and delta < -1e-10):
                    bad.add(r['baseline'])
            assert rates and len(errors)==len(rates)
            result.append([label,f'{mean(times):,.2f}',f'{max(errors):.4%}',f'{len(bad)} / {len(rates)}'])
        comparisons[panel]=result

    from statistics import median
    fine=list(csv.DictReader(open(data/'fine.csv')))
    for group in ['screen','extra']:
        out=[]
        for key,label in [('bayes','Bayesian'),('lr','Signed likelihood root')]:
            cells=[r for r in fine if r['group']==group and r['name']==key]
            assert len(cells)==8*(51 if group=='screen' else 48)
            assert all((float(r['win'])<.05 and float(r['change'])<=0) if r['gap']=='0.01'
                       else float(r['change'])>=-1e-10 for r in cells if float(r['gap'])>0)
            t=mean(float(r['traffic']) for r in cells if float(r['gap']) in [0,.03])
            peak=max(float(r['win']) for r in cells if r['gap']=='0.01')
            out.append([label,f'{t:,.2f}',f'{peak:.4%}',f'0 / {len(cells)//8}'])
        comparisons[group]=out
    for panel,records in comparisons.items():
        base=float(records[1][1].replace(',',''))
        for record in records:
            diff=float(record[1].replace(',',''))-base
            record.insert(2,'Reference' if not diff else f'{abs(diff):.2f} '+('more' if diff>0 else 'fewer'))
    times=list(csv.DictReader(open(data/'timing.csv')))
    blocks=[]
    for mode,title,unit,scale in [('direct','Direct decision','µs',1000),('build','Build both cutoffs','ms',1e6),('lookup','Batched lookup','ns',1)]:
        table=[]
        for n in [64,256,1024,3000,6250,16384]:
            a,b=[median(float(x['ns'])/scale/(1 if mode=='build' else int(x['units'])) for x in times if x['case']==f'{mode}-{n}' and x['method']==method) for method in ['bayes','lr']]
            diff='Within 1%' if abs(a/b-1)<.01 else f'{a/b:,.1f}× as long' if a>=2*b else f'{abs(a/b-1):.1%} '+('more' if a>b else 'less')
            table.append(f'<tr><td>{n:,}</td><td>{a:.3f}</td><td>{b:.3f}</td><td>{diff}</td></tr>')
        blocks.append(f'<h3>{title} ({unit})</h3><div class="scroll"><table><thead><tr><th>Per arm</th><th>Bayesian</th><th>Likelihood root</th><th>Bayesian time vs root</th></tr></thead><tbody>{"".join(table)}</tbody></table></div>')
    scaling=json.loads((data/'scaling.json').read_text())
    explanations={}
    for family,_,_ in scaling[0]:
        text,key=SCALE[family]
        explanations[family]=[text,links.get(key or family,'')]
    assert len(scaling[0])==27 and len(scaling[1])==87
    for slug,title,values in [
        ('scaling','How 27 algorithms scale',dict(DATA=scaling,CONTEXT=explanations)),
        ('split-test','Bayesian A/B testing',dict(MATCHED=comparisons,DESIGNS=designs,FRESH=fresh,ROWS=rows))
    ]:
        main=(data/(slug+'.inc')).read_text().replace('<!--TIMINGS-->',''.join(blocks))
        main=main.replace('<!--THOMPSON-->',links['split-test']).replace('<!--INFO-->',links['curiosity'])
        html=frame(title,'<div class="study">'+main+'</div>').replace('</head>',
            f'<link rel="stylesheet" href="studies.css">\n<script defer src="{slug}.js"></script>\n</head>')
        script=(data/(slug+'.js.in')).read_text().replace('/*WASM*/',base64.b64encode(wasm).decode())
        for key,value in values.items():
            assert '/*'+key+'*/' in script
            script=script.replace('/*'+key+'*/',json.dumps(value,allow_nan=False,separators=(',',':')))
        for suffix,text in [('.html',html),('.js',script)]:
            path=root/(slug+suffix)
            if check:
                if path.read_text()!=text:raise SystemExit(f'Stale {path.name}')
            else:path.write_text(text)
