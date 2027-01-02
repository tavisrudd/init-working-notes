"""Build the additional experiments from recorded measurements."""
import base64
import csv
import json

def render(root,frame,check):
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

    scaling=json.loads((data/'scaling.json').read_text())
    assert len(scaling[0])==27 and len(scaling[1])==87
    for slug,title,values in [
        ('scaling','How 27 algorithms scale',dict(DATA=scaling)),
        ('split-test','Bayesian A/B testing',dict(MATCHED=comparisons,DESIGNS=designs,FRESH=fresh,ROWS=rows))
    ]:
        main=(data/(slug+'.inc')).read_text()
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
