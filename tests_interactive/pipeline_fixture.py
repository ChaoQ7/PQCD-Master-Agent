"""A physically consistent input; the fake below simulates only tool execution."""
import json
from pathlib import Path
import yaml
from workflow import STAGES

FIXTURE_TASK = '计算 B⁻(b anti_u) → π⁻(d anti_u) 的 Fplus、F0，q²=0，采用已明确的 LO 大反冲近似，忽略末态质量平方。'
FIXTURE_PLAN = """task:
  name: fixture
  description:
    process:
      initial: B
      finals: [{id: final1, name: pi}]
    observable: Fplus and F0 at q2=0
  matrix_element:
    definition: <pi|J_Gamma|B>
    coefficient_policy: unit
    insertion_factor: '1'
interaction:
  kind: operator
  names: [vector_current]
kinematics:
  coordinates: light_cone
  component_order: [plus, minus, x, y]
  vectors: [{id: q, expression: p-p_prime}]
  constraints:
    mass_squared: {initial: M**2, final1: 0}
    q2: 0
  states:
  - state: initial
    momentum: p
    convolution:
      independents: [{independent_parton: k1, fraction: x1, transverse_components: [k1x, k1y]}]
    partons:
    - {constituent: anti_u, momentum: k1, components: ['M*x1/Sqrt(2)', 0, k1x, k1y]}
    - {constituent: b, momentum: k2, components: ['M*(1-x1)/Sqrt(2)', 'M/Sqrt(2)', '-k1x', '-k1y']}
  - state: final1
    momentum: p_prime
    convolution:
      independents: [{independent_parton: k3, fraction: x2, transverse_components: [k2x, k2y]}]
    partons:
    - {constituent: anti_u, momentum: k3, components: [0, 'M*x2/Sqrt(2)', k2x, k2y]}
    - {constituent: d, momentum: k4, components: [0, 'M*(1-x2)/Sqrt(2)', '-k2x', '-k2y']}
calculation:
  gs_power: 2
  loops: 0
  twists: [twist-unclassified, twist-2, twist-3]
  approximations: ['numerator: k1x=0,k1y=0,k2x=0,k2y=0; numerator: m_b=M,m_d=0; numerator: x1=0; denominator: m_b=M,m_d=0']
output:
  items: [amplitude, coefficients, convolution_formula, numerical_result]
  numeric_parameters:
    symbols: {M: 5.28, q2: 0, epsilon: 0}
"""
FIXTURE_STRATEGY = """matrix_element_definitions:
- interaction: vector_current
  current: vector
  matrix_element: <pi|J_Gamma|B>
  decomposition: J = a*p + b*p_prime
  conventions: q=p-p_prime; Fplus=(a+b)/2; F0=Fplus+q2*(a-b)/(2*M**2), neglect final mass squared.
  basis: [p, p_prime]
  coefficients: [a, b]
  observables:
    Fplus: (a+b)/2
    F0: (a+b)/2 + q2*(a-b)/(2*M**2)
extraction_method:
- interaction: vector_current
  method: gram_projection
  steps: [Solve the two independent vector components.]
  checks: [Reconstruct every component with zero residual.]
"""
def public_fixture_plan():
    from tools.physical_plan import model_plan_from_internal
    from tools.task_contract import parse_process_answer
    return model_plan_from_internal(yaml.safe_load(FIXTURE_PLAN),parse_process_answer('B- -> pi-'))


RUN_REQUEST = {'review_notes':'Test fixture only; no physical calculation.','engine':'native','algebra_backend':'helicity'}
REQUEST = {'plan_yaml': FIXTURE_PLAN, 'strategy_yaml': FIXTURE_STRATEGY,
           'review_notes': 'Test fixture only; no physical calculation.',
           'engine': 'native', 'algebra_backend': 'helicity'}


def seed_review(session, request=REQUEST, decision='pass', blocking=0):
    """Seed reviewed host drafts to test the controller without a model call."""
    from agent_dialogue import sha256_text
    from planning_host import canonical_drafts
    drafts=canonical_drafts({'plan':public_fixture_plan()})
    (session.directory/'strategy-reduction.json').write_text(json.dumps(drafts['strategy_reduction']))
    (session.directory/'flavor-selection.json').write_text(json.dumps(drafts['flavor_selection']))
    for name in ('plan','strategy'):
        (session.directory/(name+'.draft.yaml')).write_text(drafts[name+'_yaml'])
    session.state.update(engine=request.get('engine','native'),algebra_backend=request.get('algebra_backend','helicity'))
    session.state['plan_review'] = {
        'plan_sha256': sha256_text(drafts['plan_yaml']),
        'strategy_sha256': sha256_text(drafts['strategy_yaml']),
        'strategy_reduction_sha256':sha256_text(json.dumps(drafts['strategy_reduction'],sort_keys=True,ensure_ascii=False)),
        'flavor_selection_sha256':sha256_text(json.dumps(drafts['flavor_selection'],sort_keys=True,ensure_ascii=False)),
        'decision': decision, 'blocking': blocking, 'findings': [], 'checks': [],
        'summary': 'fixture', 'reviewer': 'fixture'}


class FakeBridge:
    def __init__(self, root):
        self.root=Path(root);self.directory=self.root/'run_fixture';self.calls=[]
        self.fail_at=None;self.interrupt_at=None;self.omit_numeric=False
    def run_directory(self, run_id):
        assert run_id=='run_fixture'
        return self.directory
    def context(self, states=None, two_meson=False):
        import bridge
        return bridge.context(states=states,two_meson=two_meson)
    def prepare(self, plan, strategy, **settings):
        self.plan=yaml.safe_load(plan);self.settings=settings
        self.directory.mkdir(parents=True,exist_ok=True)
        (self.directory/'exec').mkdir(exist_ok=True)
        self.record={'status':'prepared','required_stages':list(STAGES),'stages':[],
                     'artifacts':{},'engine':settings['engine'],'algebra_backend':settings['algebra_backend']}
        self.save()
        return self.status('run_fixture')
    def save(self):
        (self.directory/'execution.json').write_text(json.dumps(self.record))
    def status(self, run_id):
        return {**self.record,'run_id':run_id,'stages':[dict(e) for e in self.record['stages']]}
    def step(self, run_id, stage):
        self.calls.append(stage)
        if self.interrupt_at==stage:raise KeyboardInterrupt()
        entry={'stage':stage,'status':'error' if self.fail_at==stage else 'ok','artifacts':{}}
        if self.fail_at==stage:
            self.record.update(status='error',error='test failure')
        else:
            names={'X-diagram':('feynman.pdf','pdf'),'X-amplitude':('amplitudes.py','amplitudes'),
                   'X-simplify':('amplitudes.simplified.py','simplified'),'X-resummation':('sudakov.py','sudakov'),
                   'X-numerical':('numeric.json','numeric')}
            filename,key=names[stage];path=self.directory/'exec'/filename
            if stage=='X-numerical':
                self.record['integration_performed']=not self.omit_numeric
                if not self.omit_numeric:path.write_text(json.dumps({'status':'evaluated','observables':{'test_value':{'real':0.25,'real_error':0.01}}}))
            else:path.write_text('test artifact')
            if path.exists():entry['artifacts'][key]=str(path)
            self.record['artifacts'].update(entry['artifacts'])
            self.record['status']='ok' if stage=='X-numerical' else 'running'
        self.record['stages'].append(entry);self.save()
        return self.status(run_id)
