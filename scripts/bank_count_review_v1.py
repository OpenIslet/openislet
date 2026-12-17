"""Versioned, non-authorising review of pure master-bank count evidence.

Use review() with the original JSON bytes. For the corresponding observation in
a ledger use review_atom() with those bytes as well. Never use a previously
decoded float as the source record. Only the count subcheck can pass. A
historical result remains a record, never an input authorising reassessment.
"""
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


VERSION = 'pure-bank-count/1'
ENDPOINT = 'mcb_tier6b_pure_hpsc_clonogenic_escape'
MINIMUM = 299_573_228
BASE = '6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2'
SHORT = 'HOLD_INCONCLUSIVE_INSUFFICIENT_INDEPENDENT_DENOMINATOR'
INVALID = 'HOLD_UNVERIFIED_BANK_COUNT'
FACTORS = ('eta_spike_recovery_l95', 'f_clonogenic')
SCOPE = ('product_variant_id', 'construct_sha256', 'donor_seedline_id', 'mcb_id')


# Pin the replay dependency before running its module-level code.
_PARENT = Path(__file__).with_name('wetlab_contract.py')
if _PARENT.is_symlink() or sha256(_PARENT.read_bytes()).hexdigest() != BASE:
    raise ImportError('Unrecognised count review dependency')
from . import wetlab_contract as historical


def _require(condition):
    if not condition:
        raise ValueError(INVALID)


def _unique(pairs):
    # Reject duplicate fields. Retain a uniquely attributable positive
    # count even if a separate calibration field is duplicated.
    obj = dict(pairs)
    if len(obj) != len(pairs):
        keys = [k for k, _ in pairs]
        for key in set(keys):
            if keys.count(key) > 1:
                obj[key] = None
        obj[None] = None
    return obj


def _number(token):
    # Invalid controls must not obscure a separately readable positive count.
    if len(token) > 96:
        return None
    try:
        value = Decimal(token)
    except ArithmeticError:
        return None
    return value if value.is_finite() and abs(value.as_tuple().exponent) <= 256 else None


def _integer(token):
    return int(token) if len(token) <= 32 else None


def _decode(raw):
    _require(type(raw) is bytes and 0 < len(raw) <= 8192)
    obj = json.loads(raw.decode('utf-8'), object_pairs_hook=_unique, parse_float=_number,
                     parse_int=_integer, parse_constant=lambda unused: None)
    _require(type(obj) is dict and obj.get('version') == VERSION)
    _require(obj.get('endpoint_id') in (ENDPOINT, ENDPOINT.upper()))
    return obj


def _contract_intact():
    path = Path(__file__).with_name('wetlab_contract.py')
    return (not path.is_symlink() and path.resolve() == Path(historical.__file__).resolve()
            and sha256(path.read_bytes()).hexdigest() == BASE)


def _check(data, *, atomic):
    keys = {'version', 'endpoint_id', 'k', 'n', 'controls'}
    _require(set(data) == (keys | {'atom_sha256', 'scope', 'sample_unit_id', 'campaign_id'} if atomic else keys))
    k, n = data['k'], data['n']
    _require(type(k) is int and type(n) is int and 0 <= k <= n and n > 0)
    factors = data['controls']
    _require(type(factors) is dict and set(factors) == set(FACTORS))
    for x in factors.values():
        _require(type(x) in (int, Decimal) and 0 < x <= 1)
    # The published calculator supplies the continuous statistical bounds.
    # Only the original decimal record can establish the two exact floors.
    detection = Fraction(factors[FACTORS[0]]) * Fraction(factors[FACTORS[1]])
    _require(_contract_intact())
    out = historical.evaluate_rare_event_count_iip0024(
        gate_id=ENDPOINT.upper(), k=k, n=n, max_u95_fraction=1e-8,
        require_observed_zero=True, use_poisson_protocol_floor=True,
        require_explicit_calibration=True, **{s: float(factors[s]) for s in FACTORS})
    if out['status'] == 'PASS':
        if detection < Fraction(1, 2):
            out.update(status='HOLD_TIER6B_UNQUALIFIED_FRACTION',
                       reason='TIER6B_DETECTION_BELOW_0P50_FLOOR')
        elif n * detection < MINIMUM:
            out.update(status=SHORT, reason='PURE_BANK_EFFECTIVE_MINIMUM')
    return out


def _receipt(raw, check):
    failed = check['status'] == 'FAIL_HARD_STOP'
    return dict(version=VERSION, source_sha256=sha256(raw).hexdigest() if type(raw) is bytes else None,
                parent_sha256=BASE, count_check=check, status='STOP' if failed else 'HOLD',
                execution_supported=False, bank_qualification_authorized=False,
                inherited_approval=False, effective_execution_permitted=False,
                release_authorizing=False)


def _recognized(atom):
    # An identical class loaded under a second name can preserve adverse
    # evidence. An unrelated type cannot inherit a positive result.
    cls = type(atom)
    if cls is historical.AtomicObservation:
        return True
    ctx = getattr(cls.__init__, '__globals__', {})
    return (ctx.get('AtomicObservation') is cls and ctx.get('__file__') is not None
            and Path(ctx['__file__']).resolve() == Path(historical.__file__).resolve() and _contract_intact())


def _review(raw, atom, atomic):
    # An independently attributable stop takes precedence over missing controls.
    try:
        if (atomic and _recognized(atom) and
                atom.endpoint_id in (ENDPOINT, ENDPOINT.upper()) and atom.scope_type == 'MCB_SCOPE' and
                atom.kind == 'EXACT_INTEGER_COUNT' and type(atom.value_or_k) is int
                and atom.value_or_k > 0):
            return _receipt(raw, {'status': 'FAIL_HARD_STOP'})
        data = _decode(raw)
        k = data.get('k')
        if atomic:
            _require(_recognized(atom) and atom.endpoint_id in (ENDPOINT, ENDPOINT.upper())
                     and atom.scope_type == 'MCB_SCOPE' and atom.kind == 'EXACT_INTEGER_COUNT')
            _require(data['atom_sha256'] == atom.atom_sha256 and atom._campaign_explicit)
            _require(data['scope'] == dict(zip(SCOPE, atom.scope_key.as_tuple())))
            _require(atom.campaign_id == data['campaign_id'] and atom.sample_unit_id == data['sample_unit_id'])
        if type(k) is int and k > 0:
            return _receipt(raw, {'status': 'FAIL_HARD_STOP'})
        if atomic:
            _require(atom.endpoint_id == ENDPOINT)
        out = _check(data, atomic=atomic)
        if atomic:
            _require(type(atom.value_or_k) is int and type(atom.se_or_n) is int)
            _require(atom.value_or_k == k and atom.se_or_n == data['n'])
            _require(set(atom.controls) == set(FACTORS))
            for field in FACTORS:
                seen = atom.controls[field]
                _require(type(seen) in (int, float) and Decimal(str(seen)) == data['controls'][field])
    except (ValueError, TypeError, ArithmeticError, RecursionError, OSError, AttributeError, KeyError):
        out = {'status': INVALID}
    return _receipt(raw, out)


def review(raw):
    """Review one original count record. Unknown versions and duplicate keys hold."""
    return _review(raw, None, False)


def review_atom(raw, atom):
    """Review only the bound bank observation. It cannot qualify a lot or bank."""
    return _review(raw, atom, True)


def review_ledger(batches, provenance, *, campaign, originals):
    """Add the versioned count decision to a historical ledger, with no operating permissions.

    originals maps each applicable atom digest to its original versioned record.
    Never use historical approval as a new decision. An adverse record remains
    visible even if another observation for the same bank would pass.
    """
    holds = {'REVIEW_ONLY'}
    stopped = False
    seen = set()
    rejected = set()
    evidence = {}
    prior_status = None
    errors = (ValueError, TypeError, ArithmeticError, RecursionError, OSError, AttributeError, KeyError)
    try:
        _require(type(provenance) is dict and type(batches) is list)
        target = tuple(provenance[field] for field in SCOPE)
        sources = originals if type(originals) is dict else {}
        for batch in batches:
            if type(batch) is not dict:
                rejected.add(INVALID)
                continue
            atoms = batch.get('atoms', [])
            if type(atoms) is not list:
                rejected.add(INVALID)
                if type(atoms) is not tuple:
                    continue
            for atom in atoms:
                if not _recognized(atom):
                    rejected.add(INVALID)
                    continue
                if atom.endpoint_id.strip().lower() != ENDPOINT:
                    continue
                if atom.scope_type != 'MCB_SCOPE' or atom.scope_key.as_tuple() != target:
                    rejected.add(INVALID)
                    continue
                digest = atom.atom_sha256
                assessed = review_atom(sources.get(digest), atom)
                stopped |= assessed['status'] == 'STOP'
                status = assessed['count_check']['status']
                if status != 'PASS':
                    rejected.add(status)
                if digest in seen:
                    rejected.add(INVALID)
                seen.add(digest)
                evidence[digest] = assessed['source_sha256']
        _require(seen and seen == set(sources))
    except errors:
        rejected.add(INVALID)
    try:
        _require(_contract_intact())
        prior = historical.evaluate_iip0024_atomic_stage0_ledger(
            batches, provenance, target_campaign_id=campaign,
            root=Path(__file__).resolve().parents[1])
        prior_status = prior['overall_status']
        stopped |= bool(prior.get('hard_stop_precedence_winner') or
                        prior_status in ('FAIL_HARD_STOP', 'HARD_SAFETY_STOP_REJECTED'))
        holds.update(prior.get('holds', ()))
    except errors:
        rejected.add(INVALID)
    holds.update(reason + ':' + ENDPOINT for reason in rejected)
    status = 'FAIL_HARD_STOP' if stopped else (INVALID if INVALID in rejected else min(rejected, default='PASS'))
    result = _receipt(None, {'status': status})
    result.update(status='STOP' if stopped else 'HOLD', holds=sorted(holds),
                  historical_status=prior_status, sources=evidence)
    return result

def main(argv=None):
    """Run with python -B -m scripts.bank_count_review_v1 [new|reassess]."""
    import argparse
    import sys
    parser = argparse.ArgumentParser(description='Check original JSON evidence from standard input.')
    parser.add_argument('purpose', choices=('new', 'reassess'), default='new', nargs='?')
    args = parser.parse_args(argv)
    receipt = review(sys.stdin.buffer.read(8193))
    receipt['purpose'] = args.purpose
    print(json.dumps(receipt, allow_nan=False, sort_keys=True))
    return 3 if receipt['status'] == 'STOP' else 2


if __name__ == '__main__':
    raise SystemExit(main())
