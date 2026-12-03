"""Maintain separate S-wave CQ records from the approved form-factor registry.

No P-wave moment processor, extra reflection or runtime charge lookup is used.
"""
from copy import deepcopy
import json
from pathlib import Path

KPI = [
 ('kplus_piminus','K+','pi-','d','s','1'),
 ('kzero_pi0','K0','pi0','d','s','-1/Sqrt(2)'),
 ('kplus_pi0','K+','pi0','u','s','-1/Sqrt(2)'),
 ('kzero_piplus','K0','pi+','u','s','1'),
 ('kminus_piplus','K-','pi+','s','d','1'),
 ('kbarzero_pi0','Kbar0','pi0','s','d','-1/Sqrt(2)'),
 ('kminus_pi0','K-','pi0','s','u','-1/Sqrt(2)'),
 ('kbarzero_piminus','Kbar0','pi-','s','u','1'),
]
R = 'Sin(145*Pi/180)/(Sqrt(2)*Cos(145*Pi/180))'


def rebuild(library):
    library=Path(library)
    registry=json.loads((library/'TWO_MESON_FORM_FACTORS_S.cq').read_text())
    # Only the common indexed field contract is reused, never P-wave DA terms,
    # angle factors, daughter exchange phases or numerical_conversion metadata.
    template=json.loads((library/'LCDA_2M_P.cq').read_text())[0]
    refs=[dict(doi='10.1140/epjc/s10052-021-09608-5',equations=['(34)-(40)','(55)-(60)','(64)-(69)'],pdf_pages=[8,9,10,11]),
          dict(doi='10.1140/epjc/s10052-024-13087-9',equations=['(42)','(B2)-(B7)'],pdf_pages=[8,16,17])]
    projectors=[];models=[];channels=[];mixing={}
    for name,line_id,label,daughters,q,aq,cg,flavor in (
        [(label+'_S','lass_epjc2021',label,[h1,h2],q,aq,cg,None) for label,h1,h2,q,aq,cg in KPI]
        + [('piplus_piminus_'+line+'_S',line,'piplus_piminus',['pi+','pi-'],'q2','q2','1',None) for line in ['f500_bw','f500_bugg']]
        + [(label+'_f980'+('_'+flavor+'bar' if flavor else '')+'_S','f980_'+pair,label,daughters,q,q,'1',flavor)
           for pair,label,daughters in [('pipi','piplus_piminus',['pi+','pi-']),('kk','kplus_kminus',['K+','K-'])]
           for flavor,q in [(None,'q2'),('uu','u'),('dd','d'),('ss','s')]]
    ):
        line=deepcopy(registry['models'][line_id]);pair=line['pair']
        channel=dict(label=label,pair=pair,wave='S',daughters=daughters,coefficient=cg,
                     coefficient_location='projector_normalization',application_count=1,
                     normalization=('physical_charged_pion_reference' if pair=='kpi' else 'physical_charged_reference'),
                     factor_included_in_form_factors=True,model=line_id)
        if pair=='kpi':
            channel.update(reference_channel={'u':'kzero_piplus','d':'kplus_piminus','s':('kbarzero_piminus' if aq=='u' else 'kminus_piplus')}[q],
                coefficient_kind='relative_charge_amplitude',
                reference_convention='F_S is explicitly defined here in the physical charged-pion reference convention; no additional sqrt(2/3). The isolated LHCb line shape does not fix an absolute scalar-current normalization.',
                phase_convention='charged-pion reference amplitude +1; neutral-pion partner -1/sqrt(2); conjugates use the same real convention',
                mass_treatment='each charge channel retains its own daughter masses; relative coefficient is an isospin amplitude convention, not an exact rate ratio',
                source='user_physical_reference_choice_2026-11-23; LHCb_EPJC78_1019_Eqs4_6_9_10' )
        p={k:deepcopy(template[k]) for k in ['matrix_element','field_convention','momentum_fractions','charge_conjugation']}
        p['reference_vectors']=dict(kind='lightlike_dual_pair',along='n',opposite='v',normalization='SP(n,v)=1',source='library/lcda/S_WAVE_LCDA.md: n along the pair flight direction, v its null dual')
        p.update(name=name,type='S-wave two-meson',state='final',normalization='('+cg+') / Sqrt(2 * nc)',
                 source='10.1140/epjc/s10052-021-09608-5' if pair!='kk' else '10.1140/epjc/s10052-024-13087-9',
                 **{'twist-2':['GS(p) * phi_pair_s_0'],
                    'twist-3':['omega * Identity4 * phi_pair_s_s','omega * (GS(n) * GS(v) - Identity4) * phi_pair_s_t']})
        for key in ['matrix_element','field_convention','charge_conjugation']:
            p[key]['references']=deepcopy(refs)
        p['matrix_element']['operator_latex']=r'\langle h_1(p_1)h_2(p_2)|\bar q2_{beta}^{b}(y)q1_{alpha}^{a}(0)|0\rangle'
        p['field_convention']['pair_charge_channel']=deepcopy(channel)
        p['field_convention']['s_wave_model']=line_id
        p['field_convention']['allowed_constituents']=([[q,'anti_'+aq]] if pair=='kpi' or flavor else
            [[f,'anti_'+f] for f in (['u','d'] if line_id.startswith('f500') else ['u','d','s'])])
        for f,new in zip(p['field_convention']['fields'],[q,aq]):f['flavor']=new
        ff=p['momentum_fractions']
        ff['field_fractions'][0]['flavor']=q;ff['field_fractions'][1]['flavor']=aq
        for field,new in zip(p['charge_conjugation']['field_maps'],[q,aq]):field['flavor']=new
        if pair=='kpi' or flavor:
            p['field_convention']['physical_state']=dict(quark=q,antiquark=aq,constituents=[q,'anti_'+aq])
        daughter=ff['daughter_order']
        daughter['notes']=['z is a parton fraction, not a daughter-hadron fraction.','S-wave DA has no P-wave angle or polarization factors.']
        daughter['slots']=[dict(slot='h'+str(i),momentum='p'+str(i),species=h,charge='explicit_channel') for i,h in enumerate(daughters,1)]
        daughter['zeta_definition']='Not used by this S-wave projector; no P-wave angular factor.'
        daughter['notes']=['z is the positive-quark momentum fraction; daughter order is recorded separately.','S-wave scalar functions carry no 2*zeta-1 factor.']
        daughter['n_ref']='n follows the pair flight; v is its dual, n dot v=1; bind both explicitly'
        daughter['under_charge_conjugation']={'p1':'p1','p2':'p2','charges':'conjugate each daughter at its original momentum'}
        daughter['under_daughter_exchange']={'p1':'p2','p2':'p1','masses':'exchange daughter mass labels consistently; no S-wave angular factor'}
        cc=p['charge_conjugation']
        cc['state_phase']['notes']='Choose C|pi+>=|pi->, C|pi0>=|pi0>, C|K>=|anti_K>; this phase applies to the ordered daughter product.'
        cc['dirac_transpose']['conditions']=['metric (+,-,-,-)','n dot v = 1; n follows pair flight and v is dual','n,v held fixed during the Dirac transpose; direction binding is separate']
        cc['notes']=['Indexed field C map is separate from a coordinate reflection.','Explicit charged S records bind directly; do not call the P-wave odd-moment processor.','The stored t=2*z-1 expressions already contain their compensating minus signs.']
        cc['hermitian_conjugation']['strong_phases']='Unitary C does not conjugate the strong S-wave line shape.'
        p['matrix_element']['notes']=['The stored projector and all its scalar DA normalizations are retained.','The relative charge coefficient is already in normalization once; do not apply an absolute CG to the physical LASS reference.','n is lightlike along the pair flight; v is the dual direction with n dot v=1. For a minus-moving pair bind n to the global minus reference.']
        p['field_convention']['notes']=['Fields are in operator order; z belongs to the outgoing positive quark at y.','Do not apply a P-wave source_moments conversion to S-wave B1/B3.']
        params={'nc':dict(value=3,unit='1'),**line['parameters']}
        params['a_s']=dict(value=.8 if pair=='kk' else .2,unit='1',error_plus=.16 if pair=='kk' else .2,error_minus=.16 if pair=='kk' else .2,source='EPJC84_754_B5' if pair=='kk' else 'EPJC81_806_Eq69')
        if pair=='kpi':
            params.pop('a_s')
            params.update(b1=dict(value=-.57,unit='1',error_plus=.13,error_minus=.13),b3=dict(value=-.42,unit='1',error_plus=.22,error_minus=.22),delta_m=dict(value=.119,unit='GeV',uncertainty_status='not_provided'),mass_sign=dict(value=1 if q=='s' else -1,unit='1',allowed_values=[1 if q=='s' else -1]))
            pm=json.loads((library/'TWO_MESON_FORM_FACTORS_P.cq').read_text())['paper_mass_inputs']
            params['m_one']=dict(value=pm['m_k_neutral' if daughters[0] in ['K0','Kbar0'] else 'm_k_charged']['value'],unit='GeV',source='plugin_mass_input')
            params['m_two']=dict(value=pm['m_pi_neutral' if daughters[1]=='pi0' else 'm_pi_charged']['value'],unit='GeV',source='plugin_mass_input')
        aux=dict(t='2*z-1',c1='3*t',c3='5*t*(7*t**2-3)/2')
        expr0=('3*f_s/Sqrt(2*nc)*z*(1-z)*(mass_sign*delta_m/omega+b1*c1+b3*c3)' if pair=='kpi' else '-9*f_s*a_s/Sqrt(2*nc)*z*(1-z)*t')
        distributions={key:dict(expression=expr,unit='1',twist=twist) for key,expr,twist in [
            ('phi_pair_s_0',expr0,2),('phi_pair_s_s','f_s/(2*Sqrt(2*nc))',3),('phi_pair_s_t','-f_s*t/(2*Sqrt(2*nc))',3)]}
        arguments=dict(schema='pqcd.nlcda_arguments.v1',projector_file='LCDA_2M_S.cq',projector_record=name,field_fractions=deepcopy(ff['field_fractions']),charge_conjugation_same_slots=dict(z='z'),complex_conjugate_under_C=False,definition_status='explicit_library_argument_binding',notes=['Whole-model coordinate substitution only; source B1/B3/aS are unchanged.','The stored physical line shape is applied once; the projector carries only the relative charge coefficient.'])
        m=dict(name=name,source=p['source'],scale=dict(value=1 if pair=='kpi' else None,unit='GeV',evolution='none'),variables=['z','omega'],domain=['0 < z < 1','omega >= sum of physical daughter masses; omega > 0'],parameters=params,auxiliary=aux,derived=dict(f_s=dict(kind='s_wave_form_factor',model=line_id,recipe=deepcopy(line['recipe']))),distributions=distributions,argument_convention=arguments,pair_charge_channel=deepcopy(channel),s_wave=dict(model=line_id,real_coordinates=['z','omega'],threshold_expression='m_one+m_two' if pair=='kpi' else '2*m_k' if pair=='kk' else '2*m_pi'),notes=['Only relative charge coefficients are in the projector; the physical reference normalization is already in F_S. No numerical_conversion or runtime moment sign changes.','f980_pipi and f980_kk have independently selected complex coefficients.'])
        if pair!='kpi':
            p['matrix_element']['notes'][1]='The charge coefficient is already in normalization once.'
            arguments['notes'][1]='Strong line shape and CG are each applied once.'
            m['notes'][0]='CG is in projector only. No numerical_conversion or runtime moment sign changes.'
        if line_id.startswith('f980') and not flavor:
            rows=[[R,'u','anti_u'],[R,'d','anti_d'],['1','s','anti_s']]
            p['field_convention']['required_flavor_components']=rows
            mixing[name]=dict(theta_deg=145,flavor_components=rows,weight_location='kinematics.states[].flavor_components',application_count=1,reference='ssbar weight 1; each nonstrange flavor weight R',notes=['Keep the existing Fref, with no additional cos(theta).','Use the existing X-amplitude flavor expansion and coherent sum; DAs contain no R.'])
        projectors.append(p);models.append(m)
        if not any(c['label']==label and c['model']==line_id for c in channels):channels.append(channel)
    def write(name,value):(library/name).write_text(json.dumps(value,ensure_ascii=False,indent=2)+'\n')
    write('LCDA_2M_S.cq',projectors);write('NLCDA_2M_S.cq',models)
    write('PAIR_CHARGE_CHANNELS_S.cq',dict(schema='pqcd.s_wave_charge_channels.v1',channels=channels,notes=['Stored projector coefficients only; no runtime CG multiplication.','Kpi F_S is defined by the selected physical charged-pion reference convention, not inferred from the bare LASS line shape. Charged-pion references are +1; neutral-pion partners use -1/sqrt(2). Never attach an extra absolute CG to this fixed physical-reference input.','pipi/KK retain physical charged references with extra factor 1.']))
    write('S_WAVE_CONVENTIONS.cq',dict(schema='pqcd.s_wave_conventions.v1',variable='t=2*z-1',z_owner='positive_quark',mixing=mixing,scope=['pi+pi-: f500 BW/Bugg and f980','Kpi: eight I=1/2 LASS channels','K+K-: f980 with nnbar and ssbar'],limitations=['Other neutral pipi/KK charge channels are not inferred.','No automatic angle scan; changing theta requires a declared reference normalization.','No general angular S/P/D projection or independent B-to-pair form factor calculation is supplied by these input models.']))
    return len(projectors)


if __name__=='__main__':
    from tools.common import LCDA_LIBRARY
    print('S-wave records:',rebuild(LCDA_LIBRARY))
