"""Exact stage-four coefficient extraction and componentwise back substitution."""
from symbolic.engine_api import scalar as sp


def normal(value):
    cancel=getattr(sp,'cancel',None) or sp.Cancel
    def operation(x):
        expanded=sp.expand(x)
        return sp.S.Zero if expanded == 0 else cancel(expanded)
    return value.applyfunc(operation) if isinstance(value, sp.MatrixBase) else operation(value)


def entries(value):
    return list(value) if isinstance(value, sp.MatrixBase) else [value]


def reconstruction(target, basis, coefficients, *, left=None, right=None, known_residual=None):
    """Compare in the same declared representation, without upstream recomputation."""
    if len(basis) != len(coefficients) or not basis:
        raise ValueError('Projection basis/coefficient count mismatch')
    matrix = isinstance(target, sp.MatrixBase)
    shape = list(target.shape) if matrix else []
    if any(isinstance(b, sp.MatrixBase) != matrix or
           (matrix and b.shape != target.shape) for b in basis):
        raise ValueError('Projection basis and target shapes differ')
    rebuilt = sum((c*b for c,b in zip(coefficients,basis)), sp.zeros(*target.shape) if matrix else sp.S.Zero)
    def comparable(value):
        if left is not None: value = left*value
        if right is not None: value = value*right
        return value
    compared, restored = comparable(target), comparable(rebuilt)
    residual = normal(compared-restored) if known_residual is None else known_residual
    return dict(checked=True, passed=all(x == 0 for x in entries(residual)),
        comparison='declared_spinor_sandwich' if left is not None or right is not None else 'all_components',
        shape=list(compared.shape) if matrix else shape, target=compared,
        reconstructed=restored, residual=residual,
        left_projector=left, right_projector=right)


def component_projection(target, basis, *, left=None, right=None):
    """Solve exact independent component equations, then test EVERY component.

    Pivot nonzero conditions are returned: they cannot be claimed to hold at
    exceptional kinematic points. No numerical fitting or physical spin sum.
    """
    # Shape checking also precedes any multiplication by supplied projectors.
    matrix=isinstance(target,sp.MatrixBase)
    if not basis or any(isinstance(b,sp.MatrixBase)!=matrix or (matrix and b.shape!=target.shape) for b in basis):
        raise ValueError('Projection basis and target shapes differ')
    def transformed(value):
        if left is not None: value=left*value
        if right is not None: value=value*right
        return value
    columns=[entries(transformed(b)) for b in basis]
    values=entries(transformed(target)); width=len(basis)
    rows=[[col[i] for col in columns]+[values[i]] for i in range(len(values))]
    pivots=[];row_number=0
    for column in range(width):
        pivot=next((i for i in range(row_number,len(rows)) if normal(rows[i][column]) != 0),None)
        if pivot is None: raise ValueError('Degenerate or dependent physical projection basis at coefficient '+str(column+1))
        rows[row_number],rows[pivot]=rows[pivot],rows[row_number]
        divisor=normal(rows[row_number][column]);pivots.append(divisor)
        # The basis is small; the supplied amplitude can contain very large
        # rational functions. Eliminate the basis columns exactly, carrying
        # RHS expressions linearly instead of expanding their denominators
        # at every row operation. Full back substitution still checks them.
        rows[row_number]=[v if divisor == 1 else normal(v/divisor)
                          for v in rows[row_number][:-1]]+[rows[row_number][-1]/divisor]
        for i in range(len(rows)):
            if i==row_number:continue
            multiplier=rows[i][column]
            if multiplier != 0:
                rhs=rows[i][-1]-multiplier*rows[row_number][-1]
                rows[i]=[normal(a-multiplier*b) for a,b in zip(rows[i][:-1],rows[row_number][:-1])]+[rhs]
        row_number+=1
    coefficients=tuple(rows[i][-1] for i in range(width))
    report=reconstruction(target,basis,coefficients,left=left,right=right)
    report['nonzero_pivots']=pivots
    return coefficients,report


def saved_check(check, save):
    return {key: ([save(v) for v in value] if key=='nonzero_pivots' else save(value))
            if key in ('target','reconstructed','residual','left_projector','right_projector','nonzero_pivots') and value is not None
            else value for key,value in check.items()}
