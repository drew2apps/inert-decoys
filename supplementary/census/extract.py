"""SBML -> polynomial ODE -> mass-action network, in exact rational arithmetic.

For one curated BioModels SBML file this module assembles the ODE of the dynamic variables symbolically and, when every
right-hand side is a polynomial, reads a mass-action network off its monomials:

 a kinetic-law monomial c * x^alpha of a reaction with net stoichiometric vector nu (c > 0 after a sign flip)
 is the mass-action reaction alpha -> alpha + nu with rate constant c.

Variables are species AMOUNTS (a = V * concentration), so that N is the SBML stoichiometry even when compartments differ.
Nothing here uses floating point: every SBML number is read as the exact decimal that libsbml prints for it.

Categories (field `category`):
 mass_action polynomial, and every term is a reaction with a nonnegative product complex (alpha + nu >= 0)
 kinetic_poly polynomial, the orthant is invariant (Hars-Toth: negative terms of x_i' contain x_i), but some
 term is not a reaction as written
 nonkinetic_poly polynomial, but some negative term of x_i' does not contain x_i
 rational some rate is a rational, non-polynomial function of the variables
 nonpoly transcendental function, non-integer power, piecewise, ... of the variables
 time_dependent, events, algebraic_rule, varying_compartment, delay, no_dynamics, unset_value, error
"""
import json, math, sys
from fractions import Fraction as Fr
import libsbml as L


class Excl(Exception):
    def __init__(self, cat, why=''):
        self.cat, self.why = cat, why


# ---------- sparse polynomials / rational functions over Q ----------
ONE = {(): Fr(1)}
MAXTERMS = 20000


def pconst(c):
    return {(): Fr(c)} if c != 0 else {}


def padd(a, b, s=1):
    r = dict(a)
    for m, c in b.items():
        v = r.get(m, 0) + s * c
        if v == 0:
            r.pop(m, None)
        else:
            r[m] = v
    return r


def mmul(a, b):
    if not a:
        return b
    if not b:
        return a
    d = dict(a)
    for v, e in b:
        d[v] = d.get(v, 0) + e
    return tuple(sorted(d.items()))


def pmul(a, b):
    r = {}
    if len(a) * len(b) > 50 * MAXTERMS:
        raise Excl('error', 'polynomial too large')
    for ma, ca in a.items():
        for mb, cb in b.items():
            m = mmul(ma, mb)
            v = r.get(m, 0) + ca * cb
            if v == 0:
                r.pop(m, None)
            else:
                r[m] = v
    if len(r) > MAXTERMS:
        raise Excl('error', 'polynomial too large')
    return r


def pscale(a, c):
    return {m: v * c for m, v in a.items()} if c != 0 else {}


def is_const(p):
    return all(m == () for m in p)


class RF:
    """num/den, polynomials over Q; den is normalised to 1 when it is a constant."""
    __slots__ = ('n', 'd')

    def __init__(self, n, d=None):
        if d is None:
            d = ONE
        if not d:
            raise Excl('error', 'division by zero')
        if is_const(d):
            c = d[()]
            if c != 1:
                n = pscale(n, 1 / c)
            d = ONE
        self.n, self.d = n, d

    @property
    def const(self):
        return is_const(self.d) and is_const(self.n)

    def value(self):
        return self.n.get((), Fr(0))

    def __add__(self, o):
        if self.d == o.d:
            return RF(padd(self.n, o.n), self.d)
        return RF(padd(pmul(self.n, o.d), pmul(o.n, self.d)), pmul(self.d, o.d))

    def __sub__(self, o):
        if self.d == o.d:
            return RF(padd(self.n, o.n, -1), self.d)
        return RF(padd(pmul(self.n, o.d), pmul(o.n, self.d), -1), pmul(self.d, o.d))

    def __mul__(self, o):
        return RF(pmul(self.n, o.n), pmul(self.d, o.d) if not (self.d is ONE and o.d is ONE) else ONE)

    def __truediv__(self, o):
        if not o.n:
            raise Excl('error', 'division by zero')
        return RF(pmul(self.n, o.d), pmul(self.d, o.n))

    def __neg__(self):
        return RF(pscale(self.n, -1), self.d)

    def ipow(self, e):
        if e < 0:
            return RF(ONE) / self.ipow(-e)
        r = RF(ONE)
        b = self
        while e:
            if e & 1:
                r = r * b
            e >>= 1
            if e:
                b = b * b
        return r


def fr_of_float(x):
    if isinstance(x, int):
        return Fr(x)
    if math.isnan(x) or math.isinf(x):
        raise Excl('unset_value', 'NaN/inf number')
    return Fr(repr(float(x)))


FUNCS1 = {L.AST_FUNCTION_EXP: math.exp, L.AST_FUNCTION_LN: math.log, L.AST_FUNCTION_ABS: abs,
          L.AST_FUNCTION_SIN: math.sin, L.AST_FUNCTION_COS: math.cos, L.AST_FUNCTION_TAN: math.tan,
          L.AST_FUNCTION_FLOOR: math.floor, L.AST_FUNCTION_CEILING: math.ceil, L.AST_FUNCTION_TANH: math.tanh,
          L.AST_FUNCTION_SINH: math.sinh, L.AST_FUNCTION_COSH: math.cosh, L.AST_FUNCTION_ARCTAN: math.atan}


class Model:
    def __init__(self, path, zero_as=None):
        self.flags = set(); self.zero_as = zero_as
        doc = L.readSBMLFromFile(path)
        if doc.getModel() is None:
            raise Excl('error', 'no model')
        for opt in ('expandFunctionDefinitions', 'expandInitialAssignments'):
            p = L.ConversionProperties(); p.addOption(opt, True); doc.convert(p)
        self.doc = doc; m = self.m = doc.getModel()
        self.name = m.getName() or m.getId()
        if m.getNumEvents() > 0:
            raise Excl('events', f'{m.getNumEvents()} events')
        self.comp = {}
        for c in m.getListOfCompartments():
            self.comp[c.getId()] = c
        self.species = {s.getId(): s for s in m.getListOfSpecies()}
        self.params = {p.getId(): p for p in m.getListOfParameters()}
        self.arule, self.rrule = {}, {}
        for r in m.getListOfRules():
            if r.isAlgebraic():
                raise Excl('algebraic_rule')
            (self.arule if r.isAssignment() else self.rrule)[r.getVariable()] = r
        for cid in self.comp:
            if cid in self.rrule:
                raise Excl('varying_compartment')
        self.sref = {}
        self.reactions = {r.getId(): r for r in m.getListOfReactions()}
        for r in self.reactions.values():
            for sr in list(r.getListOfReactants()) + list(r.getListOfProducts()):
                if sr.isSetId():
                    self.sref[sr.getId()] = sr
                    if sr.getId() in self.arule or sr.getId() in self.rrule:
                        raise Excl('nonpoly', 'rule on a stoichiometry')
        if m.getNumInitialAssignments() > 0:
            self.flags.add('initial_assignment_left')
        # dynamic variables: reaction species (not boundary/constant/assigned) and rate-rule targets
        self.vars, self.vidx, self.vkind = [], {}, {}
        inreac = set()
        for r in self.reactions.values():
            for sr in list(r.getListOfReactants()) + list(r.getListOfProducts()):
                inreac.add(sr.getSpecies())
        for sid, s in self.species.items():
            if sid in self.arule:
                continue
            if sid in self.rrule:
                self._addvar(sid, 'rate_rule_species')
            elif s.getBoundaryCondition() or s.getConstant():
                continue
            elif sid in inreac:
                self._addvar(sid, 'species')
            else:
                self.flags.add('inert_species_as_constant')     # never changes: a constant
        for pid in self.params:
            if pid in self.rrule:
                self._addvar(pid, 'rate_rule_parameter')
        self._memo = {}
        self._stack = set()

    def _addvar(self, vid, kind):
        self.vidx[vid] = len(self.vars); self.vars.append(vid); self.vkind[vid] = kind

    # ----- sizes and initial values -----
    def volume(self, cid):
        c = self.comp.get(cid)
        if c is None:
            return Fr(1)
        if cid in self.arule:
            v = self.ev(self.arule[cid].getMath(), {})
            if not v.const:
                raise Excl('varying_compartment')
            return v.value()
        if c.isSetSize():
            v = fr_of_float(c.getSize())
            if v <= 0:
                self.flags.add('nonpositive_volume'); return Fr(1)
            return v
        self.flags.add('volume_default_1')
        return Fr(1)

    def conc_based(self, s):
        return not s.getHasOnlySubstanceUnits()

    def species_initial_amount(self, sid):
        """published initial AMOUNT of a species"""
        s = self.species[sid]; V = self.volume(s.getCompartment())
        if s.isSetInitialAmount():
            return fr_of_float(s.getInitialAmount())
        if s.isSetInitialConcentration():
            return fr_of_float(s.getInitialConcentration()) * V
        raise Excl('unset_value', f'no initial value for {sid}')

    def species_symbol_value(self, sid):
        """constant value of the SBML symbol of a species that is not a variable"""
        s = self.species[sid]; a = self.species_initial_amount(sid)
        return a / self.volume(s.getCompartment()) if self.conc_based(s) else a

    # ----- names -----
    def name_rf(self, nm, local):
        if nm in local:
            return RF(pconst(local[nm]))
        if nm in self._memo:
            return self._memo[nm]
        if nm in self._stack:
            raise Excl('error', 'cyclic rules')
        self._stack.add(nm)
        try:
            r = self._name_rf(nm)
        finally:
            self._stack.discard(nm)
        self._memo[nm] = r
        return r

    def _name_rf(self, nm):
        if nm in self.arule:
            self.flags.add('assignment_rule')
            return self.ev(self.arule[nm].getMath(), {})
        if nm in self.vidx:
            mono = {((self.vidx[nm], 1),): Fr(1)}
            if self.vkind[nm] == 'species' and self.conc_based(self.species[nm]):
                return RF(pscale(mono, 1 / self.volume(self.species[nm].getCompartment())))
            return RF(mono)
        if nm in self.species:
            return RF(pconst(self.species_symbol_value(nm)))
        if nm in self.params:
            p = self.params[nm]
            if not p.isSetValue():
                raise Excl('unset_value', f'parameter {nm}')
            v = fr_of_float(p.getValue())
            if v == 0 and self.zero_as is not None:
                self.flags.add('zero_parameter_made_generic'); v = Fr(self.zero_as)
            return RF(pconst(v))
        if nm in self.comp:
            return RF(pconst(self.volume(nm)))
        if nm in self.sref:
            return RF(pconst(fr_of_float(self.sref[nm].getStoichiometry())))
        if nm in self.reactions:
            return self.law(self.reactions[nm])
        raise Excl('error', f'unknown symbol {nm}')

    # ----- AST -> RF -----
    def ev(self, n, local):
        t = n.getType()
        ch = [n.getChild(i) for i in range(n.getNumChildren())]
        if t == L.AST_INTEGER:
            return RF(pconst(n.getInteger()))
        if t in (L.AST_REAL, L.AST_REAL_E):
            return RF(pconst(fr_of_float(n.getReal())))
        if t == L.AST_RATIONAL:
            return RF(pconst(Fr(n.getNumerator(), n.getDenominator())))
        if t == L.AST_NAME:
            return self.name_rf(n.getName(), local)
        if t == L.AST_NAME_TIME:
            raise Excl('time_dependent')
        if t == L.AST_NAME_AVOGADRO:
            return RF(pconst(Fr('6.02214179e23')))
        if t == L.AST_CONSTANT_E:
            self.flags.add('inexact_constant'); return RF(pconst(fr_of_float(math.e)))
        if t == L.AST_CONSTANT_PI:
            self.flags.add('inexact_constant'); return RF(pconst(fr_of_float(math.pi)))
        if t == L.AST_PLUS:
            r = RF({})
            for c in ch:
                r = r + self.ev(c, local)
            return r
        if t == L.AST_TIMES:
            r = RF(ONE)
            for c in ch:
                r = r * self.ev(c, local)
            return r
        if t == L.AST_MINUS:
            if len(ch) == 1:
                return -self.ev(ch[0], local)
            return self.ev(ch[0], local) - self.ev(ch[1], local)
        if t == L.AST_DIVIDE:
            return self.ev(ch[0], local) / self.ev(ch[1], local)
        if t in (L.AST_POWER, L.AST_FUNCTION_POWER):
            b, e = self.ev(ch[0], local), self.ev(ch[1], local)
            if not e.const:
                raise Excl('nonpoly', 'variable exponent')
            ev_ = e.value()
            if ev_.denominator == 1 and abs(ev_.numerator) <= 64:
                return b.ipow(ev_.numerator)
            if b.const:
                bv = b.value()
                if bv < 0:
                    raise Excl('error', 'negative base, fractional power')
                self.flags.add('inexact_constant')
                return RF(pconst(fr_of_float(float(bv) ** float(ev_))))
            raise Excl('nonpoly', 'non-integer power of a variable')
        if t == L.AST_FUNCTION_ROOT:
            deg = self.ev(ch[0], local) if len(ch) == 2 else RF(pconst(2)); b = self.ev(ch[-1], local)
            if b.const and deg.const:
                self.flags.add('inexact_constant')
                return RF(pconst(fr_of_float(float(b.value()) ** (1 / float(deg.value())))))
            raise Excl('nonpoly', 'root of a variable')
        if t in FUNCS1 or t in (L.AST_FUNCTION_LOG,):
            a = self.ev(ch[-1], local)
            if a.const:
                self.flags.add('inexact_constant')
                if t == L.AST_FUNCTION_LOG:
                    base = float(self.ev(ch[0], local).value()) if len(ch) == 2 else 10.0
                    return RF(pconst(fr_of_float(math.log(float(a.value()), base))))
                return RF(pconst(fr_of_float(FUNCS1[t](float(a.value())))))
            raise Excl('nonpoly', 'function of a variable')
        if t == L.AST_FUNCTION_PIECEWISE:
            raise Excl('nonpoly', 'piecewise')
        if t == L.AST_FUNCTION_DELAY:
            raise Excl('delay')
        if t == L.AST_FUNCTION:
            raise Excl('error', f'unexpanded function {n.getName()}')
        raise Excl('nonpoly', f'AST type {t}')

    def law(self, r):
        kl = r.getKineticLaw()
        if kl is None or kl.getMath() is None:
            self.flags.add('reaction_without_law')
            return RF({})
        local = {}
        for p in list(kl.getListOfParameters()) + ([] if not hasattr(kl, 'getListOfLocalParameters') else list(kl.getListOfLocalParameters())):
            if p.isSetValue():
                v = fr_of_float(p.getValue())
                if v == 0 and self.zero_as is not None:
                    self.flags.add('zero_parameter_made_generic'); v = Fr(self.zero_as)
                local[p.getId()] = v
        return self.ev(kl.getMath(), local)

    def stoich(self, sr):
        if sr.isSetStoichiometryMath():
            v = self.ev(sr.getStoichiometryMath().getMath(), {})
            if not v.const:
                raise Excl('nonpoly', 'variable stoichiometry')
            return v.value()
        st = sr.getStoichiometry()
        if isinstance(st, float) and math.isnan(st):
            return Fr(1)
        return fr_of_float(st)


def extract(path, zero_as=None):
    out = dict(category=None, why='', flags=[], name='')
    try:
        M = Model(path, zero_as)
        out['name'] = M.name
        terms = []                        # (alpha tuple, nu dict var->Fr, coeff Fr)
        rational = False
        for rid, r in M.reactions.items():
            nu = {}
            for sr, sg in [(x, -1) for x in r.getListOfReactants()] + [(x, 1) for x in r.getListOfProducts()]:
                sid = sr.getSpecies()
                if sid in M.vidx and M.vkind[sid] == 'species':
                    v = M.vidx[sid]
                    nu[v] = nu.get(v, 0) + sg * M.stoich(sr)
            nu = {v: c for v, c in nu.items() if c != 0}
            f = M.law(r)
            if not f.n or not nu:
                if not f.n:
                    M.flags.add('zero_rate_reaction')
                continue
            if not is_const(f.d):
                rational = True; continue
            for mono, c in f.n.items():
                terms.append((mono, nu, c))
        for vid, rule in M.rrule.items():
            if vid not in M.vidx:
                continue
            M.flags.add('rate_rule')
            f = M.ev(rule.getMath(), {})
            v = M.vidx[vid]
            if not is_const(f.d):
                rational = True; continue
            for mono, c in f.n.items():
                terms.append((mono, {v: Fr(1)}, c))
        if not M.vars:
            raise Excl('no_dynamics', 'no dynamic variable')
        if rational:
            raise Excl('rational')
        if not terms:
            raise Excl('no_dynamics', 'all rates zero')
        # merge identical (alpha, direction) pairs
        merged = {}
        for mono, nu, c in terms:
            if c < 0:
                nu = {v: -x for v, x in nu.items()}; c = -c
            key = (mono, tuple(sorted(nu.items())))
            merged[key] = merged.get(key, 0) + c
        reacs = []
        strict, kinetic = True, True
        for (mono, nut), c in merged.items():
            a = dict(mono)
            for v, x in nut:
                if a.get(v, 0) + x < 0:
                    strict = False
                    if a.get(v, 0) < 1:
                        kinetic = False
            reacs.append(dict(alpha={str(v): e for v, e in mono}, nu={str(v): str(x) for v, x in nut}, k=str(c)))
        if any(Fr(x).denominator != 1 for rr in reacs for x in rr['nu'].values()):
            M.flags.add('noninteger_stoichiometry')
        init = []
        for vid in M.vars:
            if M.vkind[vid] in ('species', 'rate_rule_species'):
                s = M.species[vid]
                try:
                    a = M.species_initial_amount(vid)
                    if M.vkind[vid] == 'rate_rule_species' and M.conc_based(s):
                        a = a / M.volume(s.getCompartment())
                    init.append(str(a))
                except Excl:
                    init.append(None); M.flags.add('missing_initial')
            else:
                p = M.params[vid]; init.append(str(fr_of_float(p.getValue())) if p.isSetValue() else None)
        out.update(category='mass_action' if strict else ('kinetic_poly' if kinetic else 'nonkinetic_poly'),
                   species=M.vars, kinds=[M.vkind[v] for v in M.vars], reactions=reacs, init=init,
                   volumes=[str(M.volume(M.species[v].getCompartment())) if v in M.species else '1' for v in M.vars],
                   conc_based=[bool(v in M.species and M.conc_based(M.species[v])) for v in M.vars])
        out['flags'] = sorted(M.flags)
    except Excl as e:
        out['category'], out['why'] = e.cat, e.why
        try:
            out['flags'] = sorted(M.flags); out['name'] = M.name
        except Exception:
            pass
    except RecursionError:
        out['category'], out['why'] = 'error', 'recursion'
    except Exception as e:                                    # noqa
        out['category'], out['why'] = 'error', repr(e)[:200]
    return out


if __name__ == '__main__':
    print(json.dumps(extract(sys.argv[1]), indent=1)[:4000])
