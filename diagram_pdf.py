"""Render stored endpoint documents to a single PDF without re-enumeration."""
from pathlib import Path
import yaml


def render_bundle(source):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.patches import FancyArrowPatch
    source = Path(source)
    documents = list(yaml.safe_load_all(source.read_text(encoding='utf-8')))
    if not documents:
        raise ValueError('No diagrams to render')
    target = source.with_suffix('.pdf')
    with PdfPages(target) as pdf:
        for start in range(0, len(documents), 8):
            batch = documents[start:start+8]
            fig, axes = plt.subplots((len(batch)+1)//2, 2, figsize=(16, 4.8*((len(batch)+1)//2)), squeeze=False)
            for index, (ax, doc) in enumerate(zip(axes.flat, batch), start+1):
                positions, ports = {}, {}
                states = doc['states']
                for i, node in enumerate(states):
                    positions[node['id']] = (0 if i == 0 else 1, .5)
                vertices = doc['vertices']
                for i, node in enumerate(vertices):
                    positions[node['id']] = (.25+.5*i/max(1,len(vertices)-1), .75 if i%2 == 0 else .25)
                for node in states+vertices:
                    for kind, values in node['components'].items():
                        for port in (values.get('ports', []) if isinstance(values, dict) else values):
                            ports[port] = (node['id'], kind)
                for edge in doc['rules']:
                    if edge.get('status', 'active') != 'active':
                        continue
                    left, kind = ports[edge['lhs']]; right, _ = ports[edge['rhs']]
                    a, b = positions[left], positions[right]
                    boson = kind.startswith('B')
                    ax.plot([a[0], b[0]], [a[1], b[1]], color='#2757a0' if boson else '#23344a', linestyle='--' if boson else '-')
                    if not boson:
                        if kind.startswith('Δ'): a,b = b,a
                        ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=12,color='#23344a'))
                for node, (x,y) in positions.items():
                    ax.plot(x,y,'o',color='#23344a',markersize=4)
                    ax.text(x,y+.06,node,ha='center')
                ax.set_title(f'Diagram {index}'); ax.set_xlim(-.15,1.15); ax.set_ylim(0,1); ax.axis('off')
            for ax in list(axes.flat)[len(batch):]: ax.axis('off')
            fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
    return str(target.resolve())
