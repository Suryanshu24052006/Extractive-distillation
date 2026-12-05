"""Check retrospective answers against packaged evidence; does not run DWSIM or a column solver."""
from pathlib import Path
import json,math,sys
ROOT=Path(__file__).resolve().parents[1]
PR=ROOT.name
if (ROOT/'results'/'level2_predict.json').exists():
 d=json.loads((ROOT/'results'/'level2_predict.json').read_text())
 rows=[r for r in d['RR1_fixed_glycol'] if r.get('ok')]
 peak=max(rows,key=lambda r:r['vv']);last=max(rows,key=lambda r:r['value'])
 assert len(rows)==20 and round(peak['value'],2)==1.60
 assert round(peak['vv'],2)==99.88 and round(last['vv'],2)==99.74
 assert peak['vv']>last['vv'] and rows[0]['Qr1']<last['Qr1']
 press=sorted([r for r in d['P2_top_kPa'] if r.get('ok')],key=lambda r:r['value'])
 def cross(field,target):
  for a,b in zip(press,press[1:]):
   if (a[field]-target)*(b[field]-target)<=0:
    return a['value']+(b['value']-a['value'])*(target-a[field])/(b[field]-a[field])
  raise AssertionError('No crossing '+field)
 lo=cross('T2_top',37);hi=cross('T2_bot',137.5);reserve=cross('T2_bot',135.5);eg=cross('T2_bot',150)
 assert round(lo,1)==6.6 and round(hi,1)==11.9 and round(reserve,1)==10.9 and round(eg,1)==20.3
 design=json.loads((ROOT/'results'/'opt_best.json').read_text())['design']
 assert lo<design['P2_top_kPa']<reserve<hi<eg
 result={'checks':'PASS','scope':'Saved-evidence consistency and interpolation only; no new process simulation','Q1':{'peak_RR':peak['value'],'peak_vv':peak['vv'],'last_RR':last['value'],'last_vv':last['vv'],'all_20_converged_in_record':True},'Q4':{'CW_lower_kPa':lo,'LP_upper_kPa':hi,'reserve_upper_kPa':reserve,'glycol_limit_kPa':eg,'selected_top_kPa':design['P2_top_kPa']}}
else:
 sys.path.insert(0,str(ROOT/'src'))
 from q1_design_curve import run
 b=json.loads((ROOT/'results'/'bridge.json').read_text());saved=json.loads((ROOT/'results'/'q1.json').read_text());calculated=run(b['ssc_true_base'])
 for key,value in calculated.items():
  if isinstance(value,(int,float)): assert math.isclose(value,saved[key],rel_tol=1e-10,abs_tol=1e-10),key
 s0=2.85+(8.8-8.5)/(9.0-8.5)*(2.77-2.85)
 s1=3.04+(7.8-7.5)/(8.0-7.5)*(2.94-3.04)
 assert math.isclose(s0,2.802) and math.isclose(s1,2.98)
 assert math.isclose(s1-s0,saved['curve_dSSC'],abs_tol=1e-12)
 pct=100*(s1/s0-1);wash_pct=100*(8.8/7.8-1)
 assert round(pct,2)==6.35 and round(wash_pct,2)==12.82
 assert saved['first_principles_lower_dSSC']<s1-s0<saved['first_principles_upper_dSSC']
 result={'checks':'PASS','scope':'Re-executed Q1 design-curve calculation only; no new plant data','Q1':{'baseline_kg_per_L':s0,'weaker_wash_kg_per_L':s1,'rise_kg_per_L':s1-s0,'rise_pct':pct,'wash_volume_rise_pct':wash_pct,'lower_case_kg_per_L':saved['first_principles_lower_dSSC'],'upper_case_kg_per_L':saved['first_principles_upper_dSSC']}}
out=ROOT/'verification'/'question_answer_checks.json';out.write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
