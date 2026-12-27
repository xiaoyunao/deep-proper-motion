"""Rebuild the pre-v2.23 science index from immutable git objects; no catalogue reads.

build: inspect both research heads and reconstruct the evidence pack, ledger and report.
verify: cold independent read using only the pack. No subprocess, git, path to private data,
network or output files are needed. --draw PATH optionally exports the historical curve. --table PATH writes the effects table.
"""
import argparse
from collections import defaultdict, Counter
import csv
from decimal import Decimal
import gzip
import hashlib
import io
import json
import pathlib
import re
import subprocess

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/summary'
MAIN = '8bb48aa4a71e820b479e4abae1e9089134889d2c'
SIDE = '9a7d7db34052219cc328d0f028216d41a2491e62'
WEB = 'https://github.com/xiaoyunao/deep-proper-motion/blob/'
PACK = OUT/'v223_history_pack.json'
EFFECTS = ROOT/'scripts/v223-history-effects.tsv'
LEDGER = OUT/'v223_history.json'
SOURCE = OUT/'v223_history_sources.json'
REPORT = ROOT/'reports/v223_experiment_history.md'
AREA = {'17w': 'wide_production', '17c': 'continuation', '17f': '2154',
        '27u': 'unified_main', '27p': 'integrated_production', '22g': 'stellar_g'}
TABLE_KEYS = {'212-'+c for c in 'pqrstuvwx'}
DUP = {'08-a':'07-a','16-b':'14-a'}
UNITS = {'检测数':'条','身份数':'条','通过数':'个','位置台阶':'mas', '北方差占比 %':'%', '北星等斜率':'mas/yr/mag','位置 P68':'mas', '点积':'(mas/yr)²', '东 1σ %':'%', '东方差占比 %':'%',
         '天顶斜率':'mas/mag', '选中数':'个','解数':'个','恢复数':'个'}
# Entries cite exact spans, deliberately excluding historic scheduler and object identifiers.
CORRECTIONS = [
    ('01','W',2275,'失效','曝光内索引误当全局索引，125 个匹配异常','改索引并重跑留出，旧留出聚合作废，关联和时基对照保留'),
    ('02','W',2225,'失效','仅看总召回可能漏掉整个 SDSS 端','撤回两版跨巡天注入率，要求双巡天、最早 SDSS 和关键组'),
    ('06','W',2172,'重试','RERUN 字符串与阈值配置缺失','修正后重验 RA 回绕、视差和 QSO 入口'),
    ('09','W',2144,'重试','稀疏读回序列化异常','显式聚合。57 个 object 无 meas 的实情另计'),
    ('09','R',3,'降级','r≥21 Gaia 的精度用途','改作诊断，暗端主验收看光谱和留出'),
    ('13','W',1608,'分母','全历元新增7479与训练新增7254','仅6687唯一回接，不能直接套用2707/7254'),
    ('21','R',9,'分母','owner 代理70119','origin 文件70120，保留一条边界差'),
    ('26','W',677,'失效','GPS1+ 旧接口空统计','122/128 场读回159949个唯一匹配，6场仍缺'),
    ('26','W',665,'重试','历史三核心缺后期 sdss.csv 布局','原始历元与检测单独核验，保留旧输入支持限制'),
    ('27p','W',406,'重试','短时基协方差外推舍入','失败路径改为直接影响矩阵传播'),
    ('28','R',16,'失效','试验默认读入地址造成两档 QSO 空分母','按签名收回561个错放拟合和16个补做，787个来源得到5142和3367个独立扫描 QSO'),
    ('213','W',163,'重试','参考网十步末变化约40 mas','校验强连接并允许65步，19个子图均小于0.015 mas'),
    ('215','W',109,'失效','把 QSO 绝对坐标先旋转后去中心','改同源先去中心。旧方向诊断作废，PM 未受影响'),
    ('216','W',94,'重试','锚星缺时间字段','保留纯星系已完成块，补齐输入列后续跑'),
    ('221','W',16,'失效','配平分母索引错位，8和18场缺旧网与时基约束','按行对齐，复用原7和15场，原 J 不变'),
    ('221','R',34,'失效','试验组合早端 M 未生效','修正后直接改变3290/3926，亮星 P68 3.742→3.768'),
    ('221','R',35,'失效','试验锚扰动符号','只改传播后东 σ 3.5404→3.5369，名义值不动'),
    ('222','R',92,'失效','自由星网一分量时间消元不稳，导数差0.001194','按源居中缩放，同成员重放305和147条。两表 H_free 最大差31.66和28.74 mas/yr'),
    ('222','W',3,'重试','迁移试验的整夜索引','转数组重验，最终 J 零差及覆盖见签出'),
]
NOT_RUN = [
    ('23','415 个外环目标扩展像素拟合','早期接框架、偏差和覆盖未共同通过'),
    ('211','候选全域替换 C0','跨夜正交响应增量 0.893 超过 0.5 mas/mag'),
    ('219','COSMOS 全体独立逐星 PM 比较','有测光机会，缺可核对的 JSP 运动和误差'),
    ('221','H 计算','早端简化未过保护。H 后由 v2.22 在冻结样本实际执行'),
    ('222','C 跨域光谱终验','56 个候选块冻结光谱配对 0，不能把 B 外区改名作为新证据'),
    ('222','全域替换 J/W/E0','独立支持和保护失败，已关闭选型')]
QUESTIONS = {'关联':'不同运动候选会多找回多少真值？','时基':'早端与重复扫描分别提供多少信息？',
 '参考':'改变公共参考平移或局部网有什么影响？','误差':'名义协方差如何对应真实散布？',
 '覆盖':'哪些来源与天区得到合格解或精度增益？','接缝':'边界修正能否在新场迁移？',
 '波段':'加入同夜和跨年波段是否同样有效？','几何':'投影度量是否改变散布或覆盖？',
 '暗星':'光度或外部运动能否证明暗星可用性？','颜色':'几何色项与固定响应如何传至自行？',
 '高速':'有观测机会的高速星中多少通过身份和矢量条件？',
 '群体':'群体均值受到多强的同场偏差？','纠错':'修正错误会改变点值还是仅影响传播？'}


def digest(b):
    return hashlib.sha256(b).hexdigest()


def encode(o):
    return json.dumps(o, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(',',':')).encode()


def write(path, obj):
    # One top-level record per line for version control, without expanding large arrays.
    def printable(v):
        if isinstance(v,dict) and len(v)>20:
            return '{\n'+',\n'.join(encode(key).decode()+': '+encode(v[key]).decode() for key in sorted(v))+'\n}'
        if isinstance(v,list) and len(v)>10:
            return '[\n'+',\n'.join(encode(item).decode() for item in v)+'\n]'
        return encode(v).decode()
    path.write_text('{\n'+',\n'.join(encode(k).decode()+': '+printable(v) for k,v in obj.items())+'\n}\n')


def git(*args):
    return subprocess.check_output(['git',*args],cwd=ROOT)


def tree(ref):
    return {name: info.split()[-1] for info,name in
            (line.split('\t') for line in git('ls-tree','-r',ref).decode().splitlines())}


def revisions():
    # Each entry is a file revision, not a new scientific sample. Never publish historic job text.
    log=git('log','--reverse','--topo-order','--full-history','--format=@%H %aI',
            '--raw','--abbrev=40','--no-renames',MAIN,SIDE).decode().splitlines()
    stamps={}
    trails=defaultdict(list)
    source={}
    for line in log:
        if line.startswith('@'):
            key, when=line[1:].split()
            stamps[key]=when
        elif line.startswith(':'):
            info,p=line.split('\t',1)
            if not (p.startswith(('src/','docs/','scripts/','reports/','results/summary/','figures/','tests/'))
                    or p in {'AGENTS.md','WORKLOG.md','PLAN.md','PROJECT_CONTEXT.md','README.md'}):
                continue
            if not re.fullmatch(r'[a-zA-Z0-9_/.-]+',p):continue
            fields=info.split()
            trails[p].append([key,fields[4],fields[3]])
            if fields[4]!='D':source[fields[3]]=key
    return stamps,trails,source


def payload(index, refs):
    # Contents of large tables are digested in a stream, never duplicated as private data.
    process=subprocess.Popen(['git','cat-file','--batch'],cwd=ROOT,
                             stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    seen={}
    raw={}
    for p,h in sorted(index.items()):
        if not p.startswith(('results/summary/','reports/','docs/')) and p not in refs:continue
        process.stdin.write((h+'\n').encode())
        process.stdin.flush()
        name,kind,size=process.stdout.readline().split()
        assert name.decode()==h and kind==b'blob'
        b=process.stdout.read(int(size))
        assert process.stdout.read(1)==b'\n'
        if p.endswith('.gz'):b=gzip.decompress(b)
        seen[p]={'blob':h,'sha256_decoded':digest(b)}
        if p.endswith('.md') or p in refs:raw[p]=b.decode()
    process.stdin.close()
    assert process.wait()==0
    return seen,raw


def alias(path):
    name=pathlib.Path(path).name
    match=re.match(r'experiment_[AB]_v(\d+)\.(\d+)',name)
    if not match:return
    standard=''.join(match.groups())
    return next((k for k,v in AREA.items() if standard==k[:2] and v in name),standard)


def number(t):
    return Decimal(t.replace('−','-').replace(',',''))


def spans(t):
    for block in t.split(','):
        bounds=block.split('-')
        yield from range(int(bounds[0]),int(bounds[-1])+1)


def table(rows):
    out=[]
    for r in rows:
        a,b=number(r['old']),number(r['new'])
        delta=b-a
        change=round(100*delta/a,4) if a>0 and r['metric'] in ['P68','位置 P68','恢复数','场 RMS','解数','选中数'] else None
        out.append(dict(r,delta=format(delta,'f'),pct_change=None if change is None else str(change),
                        improvement_pct=None if change is None or r['metric'] not in ('P68','场 RMS','位置 P68')
                        else str(-change)))
    return out


def attach(raw,reports,sources):
    with EFFECTS.open() as f:
        contract=list(csv.DictReader(f,delimiter='|'))
    assert len({r['id'] for r in contract})==len(contract)
    assert {r['id'].split('-')[0] for r in contract}==set(reports)
    for r in contract:
        block=r['id'].split('-')[0]
        p='reports/v212_science_tables.md' if r['id'] in TABLE_KEYS else reports[block]
        v=raw[p].splitlines()
        lines=[v[i-1] for i in spans(r['lines'])]
        joined=' '.join(lines).replace('−','-').replace(',','')
        for metric in ['old','new']:
            if r['id']=='25-a' and metric=='new':
                assert '108' in joined and '174' in joined and number(r[metric])==108+174
                continue
            metric_literal=r[metric].replace('−','-')
            assert re.search(r'(?<![0-9.])'+re.escape(metric_literal)+r'(?![0-9.])',joined),(r['id'],metric,metric_literal,joined[:120])
        if r['id'] in ('213-a','213-b'):
            historic=json.loads(raw['results/summary/v213_position.json'])
            band='DECam/i' if r['id']=='213-a' else 'DECam/g'
            x=historic[band]['test']
            assert x['sources']==int(r['n'])
            for k,col in enumerate(['old','new'],1):
                assert round(x['response'][k][0],1)==float(number(r[col]))
        if r['topic'] not in QUESTIONS:raise ValueError(r['topic'])
        r['units']=UNITS.get(r['metric'],'mas/yr')
        quantity='对象'
        if block.startswith('17'):quantity='平方度'
        if r['id'] in ['01-b','212-a','212-g','212-h']:quantity='测量'
        if r['id'] in ['11-a','11-b','22g-a','219-a']:quantity='配对'
        if r['id'] in ['219-b','219-c','222-f','222-g']:quantity='场'
        if r['id'] in ['02-c','02-d','23-b']:quantity='注入'
        if r['id']=='222-l':quantity='删去的参考'
        r.update(question=QUESTIONS[r['topic']],denominator_unit=quantity,
                 evidence='repeated readout' if r['id'] in DUP else
                          'injection' if quantity=='注入' else
                          'sum inferred from exhaustive disjoint counts' if r['id']=='25-a' else 'historical report',
                 status='frozen historical evidence only, no v2.23 model evaluation',
                 report=p,experiment=block,document_signature=sources[p]['sha256_decoded'],
                 excerpt_signature=digest('\n'.join(lines).encode()),
                 interval=r['interval'] or None,duplicate_of=DUP.get(r['id']))
    return contract

def spans_by_section(markdown):
    lines=markdown.splitlines()
    starts=[i for i,s in enumerate(lines) if re.match(r'^#{1,3} +',s)]
    for lo,hi in zip(starts,starts[1:]+[len(lines)]):
        yield lo,hi,lines[lo:hi]


def catalogue_section(lo,hi,lines):
    body='\n'.join(lines)
    name=lines[0].lstrip('# ').replace('|','／')
    if re.search(r'(^|\D)\d{7,}|/(?:Users|pscratch|global)/|@',name):
        name='原报告小节'
    if not re.search(r'\d',body[body.find('\n'):]) and not re.search('失败|未做|未通过|无法|暂缓',body):
        return
    def verbs(cues):
        return [k for k in cues if k in body]
    rows=[j for j,z in enumerate(lines,lo+1) if z.startswith('|') and re.search('[0-9]',z)]
    return {'name':name,'span':[lo+1,hi],'sha256':digest(body.encode()),
            'query_terms':verbs(['SDSS','NSC','DCR','DECam','Mosaic','90Prime','Gaia','QSO','S82','HLC',
                                 'GPS1+','NGC','高自行','星系','时基','权重','盲','重复','训练','评价',
                                 '开发','独立','留出','重抽','上界','区间','失败','中断','未通过','采用','计划']),
            'numbered_table_lines':rows}


def version_map(raw, reports, index, source, trails, contract):
    versions={}
    for block,p in reports.items():
        v=block.rstrip('gwcfup')
        tag='v'+v
        content=raw[p]
        rows=[]
        for doc in sorted({p}|{r['report'] for r in contract if r['experiment']==block}):
            for lo,hi,sec in spans_by_section(raw[doc]):
                info=catalogue_section(lo,hi,sec)
                if info:
                    label=block if p==doc else block+'table'
                    info['key']=f'{label}:{lo+1}'
                    info['document']=doc
                    info['effects']=[r['id'] for r in contract if r['report']==doc and lo+1<=next(spans(r['lines']))<=hi]
                    rows.append(info)
        # Explicit report links can include earlier baselines.
        links=[ref.replace('../','') for ref in re.findall(r'\]\((\.\./(?:results/summary|figures|scripts|src|docs)/[^)#?]+)',content)]
        nearby=[x for x in index if x.startswith(('docs/','scripts/','src/deep_pm/')) and
                re.search(r'[_/.-]'+tag+r'[_./-]',x) and 'history' not in x]
        codes=[x for x in nearby if x.startswith(('scripts/','src/'))]
        if not codes:
            commits=[u[0] for u in trails[p]]
            codes=[k for k,z in trails.items() if k.startswith(('src/','scripts/')) and any(r[0] in commits for r in z)]
        files=[x for x in index if x.startswith('results/summary/'+tag+'_')]
        if v=='01':files=[x for x in index if re.match('results/summary/(smoke|wrap|north|pal5)_',x)]
        if block=='22g':files=[x for x in files if x in SIDEONLY]
        if block=='22':files=[x for x in files if x not in SIDEONLY]
        if v=='18':files=[x for x in links if x.startswith('results/summary/') and x in index]
        if v=='17':files+=['results/summary/meeting_2e4a04a_plot_summary.json']
        documents=[x for x in nearby if x.startswith('docs/')]
        if v=='01':documents=[p for p in ('docs/methods.md','docs/selection_and_units.md','docs/validation_protocol.md') if p in index]
        costs=[x for x in files if re.search('ledger|cost|resource|billing',x)]
        versions[block]=dict(version='v'+v[0]+'.'+v[1:],report=p,source_commit=source[index[p]],
           report_revision=trails[p],first_snapshot=trails[p][0][0],scope_links=sorted(set(links)&set(index)),
           method_and_protocol=sorted(documents),code=sorted(codes),aggregate_files=sorted(files),
           cost_receipts=sorted(costs),sections=rows)
    return versions


def inventory(stamps,trails,index,sources,raw):
    # Exact duplicates after gzip unpacking are linked, never discarded or counted as new trials.
    files={}
    bysha={}
    for p in sorted(sources):
        if not p.startswith('results/summary/'):continue
        d=sources[p]['sha256_decoded']
        files[p]={**sources[p],'same_payload_as':bysha.get(d),'history':trails[p]}
        bysha.setdefault(d,p)
    numeric={}
    for p in sorted(sources):
        if p.startswith('reports/') or p.startswith('docs/') or p in {'AGENTS.md','README.md','WORKLOG.md','PLAN.md','PROJECT_CONTEXT.md'}:
            numeric[p]={**sources[p],'history':trails[p]}
    # Failure lines are locators, NOT additional experiments or claims that the science is wrong.
    mentions=defaultdict(list)
    for i,s in enumerate(raw['WORKLOG.md'].splitlines(),1):
        if re.search('超时|失败|作废|失效|撤回|纠错|修复|中断|错误|重试|回滚|勘误|改正|补跑|重提|取消',s):
            mentions['WORKLOG.md'].append(i)
    # Retain files that had already disappeared from the current trees as historical revisions.
    removed={k:z for k,z in trails.items() if k.startswith(('results/summary/','reports/')) and k not in index}
    code={p:z for p,z in sorted(trails.items()) if p.startswith(('src/','scripts/','figures/','tests/'))}
    return dict(main=MAIN,stellar_g=SIDE,tag='freeze-v1.2-13d4e29',timestamps=stamps,aggregates=files,
                code_figure_test_revisions=code,documents=numeric,gone_at_heads=removed,
                review_lines=mentions,revision_columns=['commit','git action','git blob, zero if deleted'])


def science(raw,contract):
    def get(k):return json.loads(raw['results/summary/'+k+'.json'])
    trials=get('v222_stats_eval')
    def select(row):
        return {k:row[k] for k in ['n','visits','estimate','held','support','riskJ','riskT','riskgal','riskfree','blocks'] if k in row}
    # The superseded v2.15 artifact was never tracked. Keep the two invalid readouts
    # as audit evidence only. Build never needs or attempts to retrieve private files.
    old={'sha256':'f47e3294a2390d06b03e01631b13a6402932bddd35b10366f2318414ce44a1b8',
         'status':'invalid. rotated before centering. do not use',
         'QSO_overlap':{'sources':6528,'n':49288,'slope':[0.23537453957283916,17.46709144713385]},
         'QSO':{'sources':6540,'n':50573,'slope':[0.22894048806480627,17.460831672231194]}}
    data={'v215_superseded':old,'v215_repair':get('v215_centered')['response'],
         'v28_dcr':get('v28_dcr_native_gates')['held'],'v222_repair':get('v222_repair'),
         'v212':get('v212_pairs'),'v212_summary':get('v212_summary'),'v212_release':get('v212_release')['inputs']['production/reference.json'],
         'v29': [r for r in get('v29_native')['rows'] if r['dimension']=='speed_bin'],
         'v222':{k:select(trials['pm'][k]) for k in ['QSO21','QSO22','test']},
         'v222_order':trials['order'],'v222_metrics':trials['metrics'],'v222_cluster':trials['cluster']['matched1'],
         'v222_fields':{k:get('v222_historic')[k]['aperture']['mean'] for k in ['21','22']}}
    return data


def assert_science(data):
    state=data['v212_summary']
    assert state['finite']==sum(state['by_mode'].values())==sum(state['coverage'].values())
    assert state['finite']<state['rows']
    rows=table(data['effects'])
    unique={q['id']:q for q in rows}
    assert len(rows)==len(unique)
    for key,prior in DUP.items():
        for k in ('n','old','new','metric'):assert unique[key][k]==unique[prior][k]
    for key in sorted(TABLE_KEYS | {'212-c','212-d','212-e'}):
        q=unique[key]
        mag=int(q['sample'].split()[-1][:2])
        mode=('joint_two_epoch' if '双历元' in q['sample'] else
              'nsc_only' if '仅 NSC' in q['sample'] else 'joint_multi_epoch')
        x,=[u for u in data['v212']['rows'] if u['mode']==mode
            and u['comparison']==q['control'].lower() and u['mag']==mag]
        assert x['ours']['n']==x['external']['n']==int(q['n'])
        for method,source in [('ours','new'),('external','old')]:
            assert round(x[method]['radial_p68'],3)==float(q[source])
    assert list(map(lambda v:round(v,4),data['v212']['confirmation']['frozen']['field']))==[1.3294,1.018]
    for row,tag in zip(data['v28_dcr'],('28-d','28-e')):
        p=unique[tag]
        assert row['n']==int(p['n'])
        for method,col in [('base','old'),('dcr','new')]:
            assert round(row[method][1],3)==float(number(p[col]))
    for tag,sample in [('215-d','test_overlap'),('215-e','QSO_overlap')]:
        record=data['v215_repair'][sample]
        assert record['sources']==int(unique[tag]['n'])
        assert [round(x,2) for x in record['slope']]==[float(number(unique[tag][k])) for k in ('old','new')]
    for sample in ('QSO_overlap','QSO'):
        assert all(data['v215_superseded'][sample][k]==data['v215_repair'][sample][k] for k in ('sources','n'))
    for role,n,offset in [('eval',305,31.66),('inside',147,28.74)]:
        roll=data['v222_repair'][role]['replayed'][0]
        assert roll[0]==n and round(roll[-1],2)==offset
    speed=[r for r in data['v29'] if r['condition']=='opportunity' and r['stage']=='adopted']
    assert sum(q['n'] for q in speed)==275079
    assert sum(q['n'] for q in data['v29'] if q['condition']=='native' and q['stage']=='adopted')==270064
    assert [q['recovery']['k'] for q in speed]==[192158,26280,1235,0]
    for tag,name in [('222-a','QSO21'),('222-b','QSO22')]:
        s=data['v222'][name]
        r=unique[tag]
        assert int(r['n'])==s['n']
        for key,m in [('old','J'),('new','T')]:
            assert float(r[key])==round(s['estimate'][data['v222_order'].index(m)][2],3)
    assert round(data['v222_cluster']['diff']['mean'][0][1],3)==1.219
    return rows


def draw(data,output):
    # The cold check uses saved paired quantiles, not an online catalogue or plotting cache.
    import matplotlib as mpl
    mpl.use('Agg')
    from matplotlib import pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(8.1,3.25),layout='constrained',sharey=True)
    for ax,mode,title in zip(axes,['joint_multi_epoch','joint_two_epoch'],['Multi-epoch','Two epochs']):
        result=sorted([x for x in data['v212']['rows'] if x['mode']==mode and x['comparison']=='xiao'],key=lambda x:x['mag'])
        assert len(result)==4
        centres=[min(q['mag']+.5,23.25) for q in result]
        for k,label,c,s in [('ours','SDSS + NSC','#075985','o'),('external','Xiao (2025)','#C24D25','s')]:
            ax.plot(centres,[q[k]['radial_p68'] for q in result],marker=s,label=label,c=c,lw=1.5)
        ax.tick_params(direction='in',right=True,top=True)
        ax.set(title=title,xlabel=r'Observed $r$ (mag)',xticks=[20.5,21.5,22.5,23.25])
        ax.legend(frameon=False,fontsize=9,loc='upper left')
    axes[0].set_ylabel(r'Common QSOs, radial $P_{68}$ (mas yr$^{-1}$)')
    buff=io.BytesIO()
    fig.savefig(buff,dpi=140,format='png')
    if output:
        with pathlib.Path(output).open('xb') as f:f.write(buff.getvalue())
    plt.close(fig)
    return digest(buff.getvalue())


def verify(data,output=None,table_path=None):
    values=assert_science(data)
    assert digest(encode(values))==data['table_sha256']
    assert digest(encode({k:v for k,v in data.items() if k!='package_sha256'}))==data['package_sha256']
    if table_path:
        with pathlib.Path(table_path).open('x',newline='',encoding='utf-8') as f:
            keys='id sample n denominator_unit metric units control variant old new delta interval interpretation report lines'.split()
            writer=csv.DictWriter(f,fieldnames=keys,extrasaction='ignore',delimiter='\t')
            writer.writeheader()
            writer.writerows(values)
    print(json.dumps(dict(paired_rows=len(values),table_sha256=data['table_sha256'],
                          archive_sha256=data['package_sha256'],png_sha256=draw(data,output))))

EARLY={
    '01':'associate','02':'validation','03':'precision_v03','04':'dark_precision','05':'pilot_validation',
    '06':'astrometry_weights','07':'regional_validation','08':'spatial_audit','09':'exposure_model',
    '10':'validation_shared','11':'fixed_reference_overlap','12':'continuous_summary','13':'continuous_conditions',
    '14':'allband_diagnostics','15':'nsc_information','16':'nsc_transfer_audit','17':'nsc_science_catalogue',
    '18':'blind_catalogue_quality','19':'production_replay_readout','20':'science_replay',
    '21':'coordinate_readout','22':'full_coordinate_quality','22g':'stellar_g_mechanism_v22',
    '23':'faint_closeout_v23','24':'stripe82_comparison_v24','25':'incremental_motion_v25',
    '26':'mother_catalogue_v26','27u':'paired_solve_v27','27p':'production_closure_v27',
    '28':'motion_science_v28','29':'chromatic_verify_v29','210':'closure_diagnostics_v210','211':'final_pairs_v211',
    '212':'unified_science_v212','213':'stellar_compare_v213','214':'stellar_final_v214','215':'stellar_control_v215',
    '216':'stellar_final_v216','217':'stellar_final_v217','218':'stellar_final_v218','219':'stellar_final_v219',
    '220':'stellar_stats_v220','221':'stellar_stats_v221','222':'stellar_stats_v222',
}
def assign_methods(versions,index,raw):
    for key,v in versions.items():
        path='src/deep_pm/'+EARLY.get(key,EARLY.get(key[:2]))+'.py'
        assert path in index,path
        v['implementation']=path
        related=[q for q in v['cost_receipts'] if q.endswith(('_ledger.json','_resource_final.json'))]
        if related:
            c=json.loads(raw[related[0]])
            if 'cpu' in c:
                value=c['cpu']['charged']
                field='cpu.charged'
            else:
                value=c['cumulative_hours']-c['historical_billed_hours']
                field='cumulative_hours - historical_billed_hours'
                assert abs(value-(c.get('new_hours',c['stage_hours'])+c['conditional_used']))<1e-8
            v['historical_stage_charge']=dict(source=related[0],field=field,billed_cpu_node_hours=value,
                                             conditional=c.get('conditional_used',0))
        if path not in v['code']:v['code'].append(path)


def human(versions,summary,rows,issues):
    z=summary
    a=[]
    emit=a.append
    emit("""# v2.23 历史判据与实测证据

**当前唯一全域解是 v2.12 签发的 J，保留原 W 和 E0。** 下表逐项索引已有结果，没有重做模型选型。v2.23 的验收测量独立列在[本轮科学表](v223_science_tables.md)。一次历史发现、对原数字的复算和正式样本的检验分开记。

[机读台账](../results/summary/v223_history.json) · [版本、脚本、图及原始汇总的修订链](../results/summary/v223_history_sources.json) · [离线证据包](../results/summary/v223_history_pack.json) · [重建程序](../scripts/v223-history.py)

## 可检索范围与缺口
""")
    emit(f"""截止研究主线 8bb48aa 与独立 g 支线 9a7d7db。检查 {z['commits']:,} 个不同提交，含早期分支、标签 freeze-v1.2-13d4e29 与 intake 支线。后两者在主线祖先中。g 支线单独列出，不能再当成全域实验。两棵树按路径取并集，同路径的不同版本可按提交取回。

|核查单位|找到|已收录|说明|
|---|---:|---:|---|
|实验报告|{z['reports']}|{z['reports']}|含跨批续报及独立支线|
|报告及 v2.12 科学表内带数量或失败说明的段落组|{z['sections']}|{z['sections']}|按标题和行区间索引，含方法、预算及限制，不能按组数声称独立实验数|
|可直接核对两端值的重点检验|{z['curated']}|{z['curated']}|{z['same_readouts']} 对明确重读已指向原行，扣除后 {z['curated']-z['same_readouts']} 行；各行仍可能共用对象|
|公开汇总文件|{z['files']:,}|{z['files']:,}|按解压后 SHA-256 归并 {z['duplicate_files']} 份，余 {z['unique_files']:,} 个内容|
|同路径汇总的后续版本|{z['revisions']}|{z['revisions']}|记录增改删和 Git 对象，修订不必然意味着原数据错误|
|明确失效的数值或解释组|{z['invalid']}|{z['invalid']}|以下列为人工逐项核对下限，不能把所有失败运行均列为科学撤回|
|安全否决或没有执行的重点路径|{z['not_run']}|{z['not_run']}|不计为独立试验|

可直接检索的证据粒度包括整篇报告、节、表行、脱敏汇总及其历史版本。实验 ID 取报告版本加批次后缀，检验号对应确定的一对估计量。同一批的重试按路径、提交及哈希回接。检验号和原始文件数量均不能等同于独立天区或重抽自由度。各版的仪器、输入、配置、适用掩码、用过的验证角色和未采纳条件详见对应固定版本方法与报告。完整脚本和已公开数组按内容地址引用，不额外复制历史大表。

重点检验的原始行定位失败 {z['unlocated']} 条，行内未单列区间 {z['ci_missing']} 条，涉及阶段缺单独资源回执 {z['no_cost']} 份。区间字段留空只代表未在此行摘录，不证明原试验没有区间。WORKLOG 的 {z['events']} 个故障或恢复关键词行另外保留原位置，包含正常的重试。仅给报告数字的检验可复算差值及舍入值，不能据此重造原始不确定度。旧私有数据是否可再生须另查 P4 三验；没有从 Git 推定私人文件可删。未进入上述记录的私有试跑、失效对话链接和未跟踪的历史缓存没有可证明的总数。不将来源不明的私人材料当作可独立复算。

## 使用这些证据的范围

|问法|可据以重读的记录|易误读处|
|---|---|---|
|长时基和重复观测能否改善同一颗星的误差|02-b → 03-a 是 Pal 5 同批亮星。12-a/b 与 13-a/b 是连续 C 区普通及重复扫描的重复读出|不能把代表性不同的天区相减推断增加一次扫描的因果效应|
|增加测量与新增源有什么区别|14-a/b、15-a/b、16-a/b 的光谱位置控制，17w/c/f 的目录产出，18-a 的盲目录|同夜测量不能视为新的长期独立约束。17w 和 17c 已计入 17f，v1.9 原区重放也须去重|
|误差与精度能否分别变化|21-a/b 先固定自行传播误差，再改变拟合权重。23-a 与 212-k 是不同范围和方向上的方差份额|条件方差中的公共项会跨源共享。不能用单源方差除以总人数证明场平均精度|
|全域母表和旧点源表有何差异|24-a、25-a、26-a、27p-a、29-e 对应先后不同入口|不能把剔除了弱形态的旧天区产出直接视为所有暗星完整度|
|哪些数字适合正式结果、讨论或附录|正式结果回接 212-c/d/e 及本轮同定义测量。讨论可用 212-f/i、215-d/e 与 222-d/f/g。附录可用 21-a、28-d/e、221-c/d 和修复记录|v2.13 以后均为局部或固定成员试验。A、B 的已见样本不是独立终验，v2.22 的面板没有替代签发 J|

## 重点效应

自行 P68 为相对实际控制值的二维残差模的第 68 百分位。位置用 mas，自行用 mas/yr。表内差统一取后减前，数值以原报告精度保存。改善率另按 100 × (1 − 后/前) 计算，不能混用分母。历史重抽区间保留各自的符号、尺度和分组。未写明星等系统时务必读回原始表头。n 默认是对象数，面积、次数、场数、配对数和注入分母在样本列单列。所有表中已有的早期参数名按当时的定义理解，尤其注意不同版本的 G、L、M 与 T。
""")
    for category,q in QUESTIONS.items():
        emit(f"### {category} · {q}\n")
        emit('|检验号|样本|n|度量|前→后|前值|后值|差|原区间或上界|判读|')
        emit('|---|---|---:|---|---|---:|---:|---:|---|---|')
        for r in rows:
            if r['topic']!=category:continue
            k=r['experiment']
            v=versions[k]
            link=WEB+r['report_commit']+'/'+r['report']+'#L'+str(next(spans(r['lines'])))
            count=r['n']
            emit(f"|[{r['id']}]({link})|{r['sample']}|{count}|{r['metric']}|{r['control']}→{r['variant']}|{r['old']}|{r['new']}|{r['delta']}|{r['interval'] or '—'}|{r['interpretation']}|")
        emit('')
    emit("""## 纠错与选择口径

同源对照不能按不相干的分母排序。212-c/d/e 与 212-p/q/r 是 **主区且实际用了两巡天的 J 与 Xiao 地基行**。双历元三档的 P68 依次比 Xiao 差 34.07%、20.86%、16.76%。212-s 至 212-x 使用 **NSC 的登记区**，包括扫描区外。双历元与 NSC 的交集三档仅 68、88、6，且 NSC 的 P68 为数千 mas/yr，单独保留在包内，不能做代表性收益。HLC 和 GPS1+ 按外部 r 统计，23–23.5 档仅 HLC 两个光度对象、一个联合解，GPS1+ 缺对象。该档没有充分暗星验证。


召回率始终要区分观测机会、进入拟合、身份接受和最终推荐。特别是 300–1,000 mas/yr 的 1,235 个恢复，对应 1,557 个搜索机会或 1,517 个原生合格机会。v2.9 的两种人为负控在该档均无通过。按 1/8 与 1/4 的抽样率，地基 3,569 与 DR3 辅助 1,832 目标的条件上界为 0.827% 和 0.805%。[原估计](experiment_A_v2.9_chromatic.md#L91)不能解释为实际目录的污染率。高速度真值分箱、提案速度和最后拟合速度不能互换。

接缝判据的失利、缺少独立外部运动、彩色响应在留夜上失效、群体偏差过大均保留。它们与程序或数据错误分列。下表的工作记录行号固定在当时提交，避免后续日志前插改变含义。

|阶段|类型|受影响环节|处置和有效范围|
|---|---|---|---|""")
    for item in issues:
        emit(f"|[{item['block']}]({WEB}{item['commit']}/{item['path']}#L{item['line']})|{item['status']}|{item['event']}|{item['resolution']}|")
    emit('''
**同域本地副本核对。** 六份 v2.12 未跟踪的旧解压表（directions_final、external、gmaps、maps、sky、support）与受控压缩表解压后逐字节相同。另有一个 v2.15 未跟踪的旧方向结果，源文件摘要 `f47e3294…`。在同样 967 个曝光组、6,528 个 QSO、49,288 次位置上，无效的 J 和 J 加 i 斜率为 +0.2354、+17.4671 mas/mag。改为同源先去中心后分别为 −6.6089、+10.6228，见检验 215-e。Gaia 组未变。旧值仅用于解释撤回，不用于科学评价。证据包只保留该版本的聚合数字和摘要。
''')
    emit('\n### 未执行的路径\n')
    for k,what,why in NOT_RUN:emit(f"- {k}　{what}。{why}。")
    emit('\n## 版本、复算入口和原始证据\n')
    emit('|阶段|报告末次修订|节索引|公开汇总文件|代表实现|阶段原账 CPU 节点小时|')
    emit('|---|---|---:|---:|---|---:|')
    for key,v in sorted(versions.items(),key=lambda z:(int(z[0][0]),int(re.match(r'\d+',z[0][1:])[0]),z[1]['source_date'])):
        c=v['source_commit']
        m=v['implementation']
        orig=SIDE if key=='22g' else MAIN
        charge=v.get('historical_stage_charge',{}).get('billed_cpu_node_hours')
        cost=f'{charge:.5f}' if charge is not None else '—'
        emit(f'|[{key}]({WEB}{c}/{v["report"]})|{c[:8]}|{len(v["sections"])}|{len(v["aggregate_files"])}|[{pathlib.Path(m).stem}]({WEB}{orig}/{m})|{cost}|')
    emit("""
每行公开汇总按阶段前缀归类。续报与复核会共享阶段文件，不能相加。代表实现指向冻结树内的入口；精确还原旧运行时，先按报告指定的提交读取，改名和已移除的旧文件可用修订链中的 Git blob。可回接的账和失败记录见 cost_receipts。缺原账不代填。表内按当期计入，v2.12 为普通 0.541111 加条件 13.699167，两个分账仍独立保留，历史节点小时也不等于今天重算的报价。

### 复现层级

1. **小包独立复算。** 只读打包的旧报告数值、正式三方各配对结果、控制样本、运动机会、同步场输出与区间。以下冷读程序按原有效数字复算差值，独立核对全域分母、已发布 J 点值及终验场均差，重画同源双历元与多历元的径向 P68。默认只在内存出图。PNG 签名依赖本地字体，数字签名独立于渲染器。
2. **完整公开聚合。** 用 sources 里的版本和 SHA-256 取已有文件，解压 .gz 后校验。恢复具体修订可使用 `git cat-file blob <blob>`。建议在独立工作副本下运行旧表图脚本。代表命令为 `python3 scripts/v212-tables.py`、`PYTHONPATH=src python3 -m deep_pm.unified_figures_v212` 和 `python3 scripts/v222-tables.py`。无需查私有源。
3. **重做原始测量。** 如需核对旧成员、真实重抽、选择条件或未保留的派生量，先核验当时签名、科学角色、缓存和环境。只有报告留存的值限于当时记录，不把本索引当成完整的逐源可再生承诺。本轮不授权重拟合、重训或生产。

```bash
python3 scripts/v223-history.py verify
python3 scripts/v223-history.py verify --draw history-check.png --table history-check.tsv
```

显式写文件时路径须全新。使用独立副本时指定 `--pack` 和证据包文件名。台账的 `pct_change` 是有意义的规模和散布在原值为正时相对变化，`improvement_pct` 只对误差幅度定义。零点、符号斜率和方差份额的差保留原单位，不将有符号量换算为收益百分比。

在拥有两个冻结提交及完整 Git 历史的本地副本中运行 `python3 scripts/v223-history.py build` 可重建历史台账和压缩前的逻辑证据包。只更新本索引的公开文件，不提交或清理。验收结论以 v2.23 总报告为准，旧记录中的下一步建议、机时和授权均不向本阶段传递。
""")
    REPORT.write_text('\n'.join(a).strip()+'\n')

def build():
    global SIDEONLY
    index=tree(MAIN)
    extras=tree(SIDE)
    SIDEONLY=set(extras)-set(index)
    index.update({p:extras[p] for p in SIDEONLY})
    reports={alias(p):p for p in index if alias(p)}
    stamps,trails,source=revisions()
    entries={'v215_centered','v28_dcr_native_gates','v222_repair','v212_pairs','v212_summary','v212_release','v29_native','v222_stats_eval','v222_historic','v213_position'}
    refs=['WORKLOG.md','PROJECT_CONTEXT.md','AGENTS.md','PLAN.md','README.md']+[
        'results/summary/'+s+'.json' for s in entries]
    refs += [p for p in index if p.endswith(('_ledger.json','_resource_final.json'))]
    sources,raw=payload(index,refs)
    master=inventory(stamps,trails,index,sources,raw)
    effects=attach(raw,reports,sources)
    for row in effects:row['report_commit']=source[index[row['report']]]
    versions=version_map(raw,reports,index,source,trails,effects)
    for v in versions.values():v['source_date']=stamps[v['source_commit']]
    assign_methods(versions,index,raw)
    issues=[]
    for key,typ,line,status,event,resolution in CORRECTIONS:
        p='WORKLOG.md' if typ=='W' else reports[key]
        issues.append(dict(block=key,path=p,line=line,commit=MAIN,status=status,
                           event=event,resolution=resolution,sha256=digest(raw[p].splitlines()[line-1].encode())))
    files=master['aggregates']
    summary=dict(commits=len(stamps),reports=len(reports),sections=sum(len(v['sections']) for v in versions.values()),
        curated=len(effects),unlocated=0,ci_missing=sum(not r['interval'] for r in effects),
        same_readouts=len(DUP),files=len(files),duplicate_files=sum(bool(v['same_payload_as']) for v in files.values()),
        unique_files=len({v['sha256_decoded'] for v in files.values()}),
        revisions=sum(len(v['history'])-1 for v in files.values()),invalid=sum(v['status']=='失效' for v in issues),
        events=len(master['review_lines']['WORKLOG.md']),not_run=len(NOT_RUN),
        no_cost=sum(not v['cost_receipts'] for v in versions.values()))
    assert set(master['aggregates'])=={p for v in versions.values() for p in v['aggregate_files']}
    assert {e['id'] for e in effects}=={q for v in versions.values() for s in v['sections'] for q in s['effects']}
    packet=science(raw,effects)
    rows=table(effects)
    packet.update(main=MAIN,side=SIDE,inputs={p:sources[p] for p in refs if pathlib.Path(p).stem in entries},
                  effects=effects,table_sha256=digest(encode(rows)))
    packet.update(package_sha256=digest(encode(packet)))
    verify(packet)
    write(PACK,packet)
    write(SOURCE,master)
    write(LEDGER,dict(summary=summary,review_input=MAIN,trial_key='experiment and id. Section key is version:heading_line',
             reconstruct_from_pack='python3 scripts/v223-history.py verify --table history-check.tsv',
             experiments=versions,effects=rows,questions=QUESTIONS,corrections=issues,
             unrun=NOT_RUN,unit_convention='new minus old. pct_change = 100*(new/old-1) when interpretable',
             evidence_levels={'effects':'reported precision and deterministic differences only',
             'packet':'signed aggregate replay','sources':'read pinned reports and aggregates by git object'},
             pack_sha256=digest(PACK.read_bytes()),sources_sha256=digest(SOURCE.read_bytes())))
    human(versions,summary,rows,issues)
    print(summary)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use a Python interpreter without -O for verification')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['build','verify'])
    parser.add_argument('--pack',type=pathlib.Path,default=PACK)
    parser.add_argument('--draw')
    parser.add_argument('--table',help='write regenerated effect table as TSV, refusing to overwrite')
    args=parser.parse_args()
    if args.action=='build':build()
    else:verify(json.loads(args.pack.read_text()),args.draw,args.table)
