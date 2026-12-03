"""Convert a scalar numerator into readable DA groups and local parameters."""
import re
import sympy as sp
from sympy.core.function import AppliedUndef


def render(name, expression, arguments, bindings, physical_symbols, printer):
    declarations=['const auto '+symbol.name+' = physical_input::'+symbol.name+';'
                  for symbol in sorted(expression.free_symbols,key=str) if symbol.name in physical_symbols]
    replacements={}
    used={s.name for s in expression.free_symbols} | set(physical_symbols)
    for index,call in enumerate(sorted(expression.atoms(AppliedUndef),key=str),1):
        if str(call.func) in ('BoundaryValue','BoundaryPower','WilsonC'):
            continue
        if str(call.func) not in bindings:
            raise ValueError('Unbound numerator function: '+str(call.func))
        alias=re.sub(r'^Da\d+', '', str(call.func))
        alias=alias[:1].lower()+alias[1:]
        base=alias
        while alias in used:alias=base+'_'+str(index);index+=1
        used.add(alias)
        # Preserve argument order from the explicit CQ binding.
        declarations.append('const Complex '+alias+' = '+printer(call)+';')
        replacements[call]=sp.Symbol(alias)
    local=expression.xreplace(replacements)
    # Keep independent DA structures, factor common constants, never merge slots.
    grouped=sp.factor_terms(sp.collect(sp.expand(local),list(replacements.values())))
    grouped=sp.bottom_up(grouped,lambda term: sp.collect(term,list(replacements.values()))
                         if term.is_Add else term)
    return ('static Complex '+name+'('+arguments+') {\n'
            +'\n'.join('    '+line for line in declarations)+'\n\n'
            +'    return '+printer(grouped)+';\n}')
