"""Library maintenance: explicit ordered P-wave pair charge channels.

CG factors live in the stored projector normalization, not in a runtime resolver.
"""
from copy import deepcopy
import json
from pathlib import Path

# Chosen external-state phases: positive charged-pion K* vertices; the pi0
# vertices within the same isodoublet have the indicated relative sign.
KPI = [
 ('kplus_piminus','K+','pi-','d','s','Sqrt(2/3)'),
 ('kzero_pi0','K0','pi0','d','s','-1/Sqrt(3)'),
 ('kplus_pi0','K+','pi0','u','s','1/Sqrt(3)'),
 ('kzero_piplus','K0','pi+','u','s','-Sqrt(2/3)'),
 ('kminus_piplus','K-','pi+','s','d','Sqrt(2/3)'),
 ('kbarzero_pi0','Kbar0','pi0','s','d','-1/Sqrt(3)'),
 ('kminus_pi0','K-','pi0','s','u','1/Sqrt(3)'),
 ('kbarzero_piminus','Kbar0','pi-','s','u','-Sqrt(2/3)'),
]


def rebuild(library):
 library=Path(library)
 ps=json.loads((library/'LCDA_2M_P.cq').read_text())
 ns=json.loads((library/'NLCDA_2M_P.cq').read_text())
 # Keep the original reference entries unchanged. Do not reinterpret their
 # existing electromagnetic/pi-pair normalizations as unit isospin states.
 ps=[r for r in ps if 'pair_charge_channel' not in r['field_convention']]
 ns=[r for r in ns if 'pair_charge_channel' not in r]
 pmap={r['name']:r for r in ps};nmap={r['name']:r for r in ns}
 channels=[]
 for label,h1,h2,q,aq,cg in KPI:
  channels.append(dict(label=label,pair='kpi',daughters=[h1,h2],quark=q,antiquark=aq,
    coefficient=cg,normalization='unit_I_half_reduced_pair',factor_included_in_form_factors=False,
    evidence='SU(2) 1/2 x 1 -> 1/2; explicit chosen daughter/state phases; isospin-limit widths 2/3 and 1/3',
    scope='Reduced Kpi input only; do not use with charge-specific form factors that already include CG.'))
 # Existing pipi form factor is a physical pi+pi- reference, not a normalized
 # ordered isospin ket. Only label that reference, without multiplying CG again.
 channels.append(dict(label='piplus_piminus',pair='pipi',daughters=['pi+','pi-'],
    coefficient='1',normalization='existing_physical_piplus_piminus_reference',
    factor_included_in_form_factors=True,evidence='Existing GS electromagnetic pion-pair form-factor reference; previous Bd/rho0 benchmark used isospin=1',
    scope='Neutral-current flavor component remains explicit in YAML; no additional CG inferred.'))
 # User-approved phi -> K+ K- charge normalization, included once here.
 channels.append(dict(label='kplus_kminus',pair='kk',daughters=['K+','K-'],
    coefficient='1/Sqrt(2)',normalization='phi_to_charged_kaon_pair',
    factor_included_in_form_factors=False,evidence='User-approved 2026-11-20 match to FFs_center.py phi -> K+ K- factor 1/sqrt(2).',
    scope='Use phi source form factors without an included charge factor; projector supplies 1/sqrt(2) once. Other resonances and neutral-kaon channels require separate matching.'))
 for channel in channels:
  for pol in ('L','T'):
   base=channel['pair']+'_P_'+pol;name=channel['label']+'_P_'+pol
   p=deepcopy(pmap[base]);n=deepcopy(nmap[base]);p['name']=n['name']=name
   info=deepcopy(channel);info.update(base_model=base,coefficient_location='projector_normalization',application_count=1)
   p['field_convention']['pair_charge_channel']=info
   n['pair_charge_channel']=deepcopy(info)
   if 'quark' in channel:
    q,aq=channel['quark'],channel['antiquark']
    def flavor(value):
     if isinstance(value,dict):return {k:flavor(v) for k,v in value.items()}
     if isinstance(value,list):return [flavor(v) for v in value]
     if isinstance(value,str):return value.replace('q2',q).replace('q1',aq)
     return value
    p=flavor(p);n=flavor(n)
    p['field_convention']['physical_state']=dict(quark=q,antiquark=aq,constituents=[q,'anti_'+aq])
    n['numerical_conversion']=dict(enabled=True,processor='source_moments_v1',
     reference=dict(quark='s',antiquark='u'),target=dict(quark=q,antiquark=aq),
     moment_orders=dict(a1_parallel=1,a2_parallel=2,a1_perp=1,a2_perp=2),
     parameter_convention='raw_source_reference',
     evidence='User Kpi review table: s anti-light keeps source odd moments; light anti-s flips before whole-DA fraction reflection.')
    n['notes']=[note for note in n['notes'] if not note.startswith(('No automatic flavor conjugation','Supplied model convention'))]
    n['notes'].append('Raw source moments use s anti-u reference with t=2*z-1. Stage-five select converts a fresh copy by target flavor; whole-model z/1-z binding is independent. CG and n_pair are unchanged.')

   p['normalization']='('+channel['coefficient']+') * ('+p['normalization']+')'
   slots=p['momentum_fractions']['daughter_order']['slots']
   for slot,particle in zip(slots,channel['daughters']):slot['charge']=particle
   n['argument_convention']['projector_record']=name
   n['argument_convention']['field_fractions']=deepcopy(p['momentum_fractions']['field_fractions'])
   n['notes'].append('Charge coefficient is included ONCE in the companion projector, not in these scalar expressions. '+channel['scope'])
   ps.append(p);ns.append(n)
 for f,rs in [('LCDA_2M_P.cq',ps),('NLCDA_2M_P.cq',ns)]:
  (library/f).write_text(json.dumps(rs,ensure_ascii=False,indent=2)+'\n')
 (library/'PAIR_CHARGE_CHANNELS_P.cq').write_text(json.dumps(dict(
  status='explicit_channel_definitions',channels=channels,
  phase_convention='Kpi: table fixes external channel phases; conjugate ordered channels have equal real coefficients. Relative signs are conventions, not inferred from branching fractions.',
  limitations=['Only Kpi reduced I=1/2 P wave has new CG coefficients.',
  'pipi pi+pi- preserves its physical reference normalization. K+K- phi channel supplies 1/sqrt(2) once; source form factors must exclude that charge factor.',
  'Other pipi/kk charge channels require a separately matched current/isospin and source normalization before generation.',
  'Explicit Kpi channels select source_moments_v1 in stage five: s anti-light keeps odd moments; light anti-s flips. Generic Kpi records remain source templates.']),ensure_ascii=False,indent=2)+'\n')
 return [r['name'] for r in ps if 'pair_charge_channel' in r['field_convention']]

if __name__=='__main__':
 import argparse
 parser=argparse.ArgumentParser();parser.add_argument('library',type=Path)
 print(json.dumps(rebuild(parser.parse_args().library),ensure_ascii=False))
