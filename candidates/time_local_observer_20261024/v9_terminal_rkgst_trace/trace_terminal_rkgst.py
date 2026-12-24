"""Read-only RKGST rejection trace for the 180 s terminal collector."""
from __future__ import annotations

import hashlib
import importlib.util
import inspect
import json
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
V8=REPO/'candidates'/'time_local_observer_20261024'/'v8_terminal_fraction_65_129'/'run_terminal_fraction.py'
OUT=HERE/'result_v3.json'

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def load_fraction():
    code=V8.read_text(encoding='utf-8')
    # Reuse its exact isolated 0.5 wrapper construction without running main.
    code=code.replace("parser.add_argument(\"--fraction\", type=float, choices=(0.5, 0.25), required=True)", "parser.add_argument(\"--fraction\", type=float, choices=(0.5, 0.25), default=0.5)")
    spec=importlib.util.spec_from_loader('v8_trace',loader=None)
    m=importlib.util.module_from_spec(spec);m.__dict__['__file__']=str(V8)
    exec(compile(code,str(V8),'exec'),m.__dict__)
    return m.load_fraction_candidate()

def main():
    if OUT.exists(): raise FileExistsError(OUT)
    candidate=load_fraction(); collection=[]
    module, transient=candidate.load_candidate(9,collection)
    import degadisx.core.rkgst as rk
    events=[]
    original=rk.rkgst
    source=inspect.getsource(original).replace('def rkgst(', 'def traced_rkgst(',1)
    marker='''            if delt > prmt[3]:  # label 250 -- error too great
'''
    inject='''            if delt > prmt[3]:  # label 250 -- error too great
                component_errors=[]
                for trace_i in range(ndim):
                    trace_arg=abs(aux[3,trace_i]+y[trace_i])
                    if trace_arg==0.0: trace_arg=0.25*abs(aux[3,trace_i])
                    if trace_arg==0.0: trace_arg=ERRSET
                    component_errors.append(float(aux[7,trace_i]*abs(aux[3,trace_i]-y[trace_i])/trace_arg))
                TRACE_EVENTS.append(dict(kind='rejection',lower=float(prmt[0]),upper=float(prmt[1]),x=float(x),h=float(h),stpmin=float(stpmin),delt=float(delt),tolerance=float(prmt[3]),component_errors=component_errors,will_fail=bool(abs(h)<stpmin)))
'''
    if source.count(marker)!=1: raise RuntimeError('unexpected rkgst rejection marker')
    source=source.replace(marker,inject,1)
    finish='''    def _finish(code: int) -> RKGSTResult:
        _fct(x, y, dery)
'''
    finish_new='''    def _finish(code: int) -> RKGSTResult:
        TRACE_EVENTS.append(dict(kind='finish',lower=float(prmt[0]),upper=float(prmt[1]),x=float(x),h=float(h),stpmin=float(stpmin),code=int(code)))
        _fct(x, y, dery)
'''
    if source.count(finish)!=1: raise RuntimeError('unexpected rkgst finish marker')
    source=source.replace(finish,finish_new,1)
    ns=dict(original.__globals__,TRACE_EVENTS=events)
    exec(compile(source,'<traced_rkgst>','exec'),ns)
    transient.rkgst=ns['traced_rkgst']
    # The interval-scaled collector was compiled dynamically by v5 and keeps
    # its own globals mapping, so patch that mapping as well.
    transient.TransientRun._collect.__globals__['rkgst']=ns['traced_rkgst']
    for cell in (transient.TransientRun._collect.__closure__ or ()):
        captured=cell.cell_contents
        if callable(captured) and getattr(captured,'__name__',None)=='_collect':
            captured.__globals__['rkgst']=ns['traced_rkgst']
    result=module.run_prefix(module.prefix('a',180.0),np.array([100.,200.,500.]))
    terminal=[e for e in events if e['lower']>179.9 or e['upper']>179.9]
    data=dict(status='COMPLETED_READ_ONLY_RKGST_TRACE',scope=dict(ode_changed=False,tolerance_changed=False,min_step_changed=False,positive_collector_deleted=False),native_result=result,collection=collection,terminal_rkgst_events=terminal,hashes=dict(candidate=sha(Path(__file__)),v8=sha(V8)))
    OUT.write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(dict(terminal_events=terminal,failures=result['native_core']['observer_failures']),indent=2))

if __name__=='__main__': main()
