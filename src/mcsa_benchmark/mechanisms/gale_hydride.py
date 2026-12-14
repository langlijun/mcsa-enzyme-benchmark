"""One declared sugar C4 / nicotinamide C4 pair; general checks remain separate."""
import math

from ..general import atom_id, distance
from .adenylate import EPS
from ..structure import InputProblem


def evaluate_mechanism(context, case):
    roles, criteria = case['reaction_atoms'], case['mechanism_criteria']
    if case['protein_copies'] != 1 or len(context['protein_chains']) != 1:
        raise InputProblem('PROTEIN_COPY_COUNT_MISMATCH', 'The 1XEL task requires one full subunit.', True)
    donor = context['ligands'][roles['donor_role']][roles['donor_C_index']]
    acceptor = context['ligands'][roles['acceptor_role']][roles['acceptor_C_index']]
    if donor['element'] != 'C' or acceptor['element'] != 'C':
        raise InputProblem('REACTION_ATOM_ELEMENT_MISMATCH', 'Both hydride reporter atoms must be carbon.')
    d = distance(donor, acceptor)
    bounds = criteria['main_axis']['distance_A']
    lo = bounds.get('min')
    hi = bounds['max']
    note_a = bounds.get('short_distance_note_below_A')
    passed = math.isfinite(d) and (lo is None or d >= lo - EPS) and d <= hi + EPS
    short_note = bool(note_a is not None and math.isfinite(d) and d < note_a - EPS)
    tags = []
    if lo is not None and d < lo - EPS:
        tags.append('REACTION_C4_C4_TOO_SHORT')
    if d > hi + EPS:
        tags.append('REACTION_C4_C4_TOO_LONG')
    diagnostics = ([{'tag': 'HYDRIDE_SHORT_DISTANCE_NOTE', 'affects_pass': False,
                     'threshold_A': note_a, 'distance_A': d}] if short_note else [])
    return {
        'criteria_id': criteria['criteria_id'], 'status': 'PASS' if passed else 'FAIL',
        'failure_tags': tags, 'diagnostics': diagnostics, 'cutoffs': criteria['main_axis'],
        'measurements': {'C4_C4_distance_A': d, 'atoms': [atom_id(donor), atom_id(acceptor)],
                         'distance_status': 'PASS' if passed else 'FAIL',
                         'short_hydride_distance_note': short_note},
        'declared_reaction_pairs': 1, 'protein_copies': 1,
        'pairing': 'Unique input UDP-galactose and oxidized NAD; no minimum-distance pairing search.',
        'general_checks_included': False, 'water_required': False, 'angles_scored': False,
        'residue_contacts_scored': False, 'scope': criteria['scope'],
    }
