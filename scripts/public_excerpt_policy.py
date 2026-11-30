"""Bounded opaque redaction references, never a free-text exemption channel."""
from __future__ import annotations

import hashlib
import re

FIELDS = frozenset({
    'verbatim_evidence_quote', 'focal_factor_X', 'outcome_variable_Y', 'comparator_X0',
    'exact_variant_or_swap_description', 'level_1_condition_and_effect',
    'level_2_condition_and_effect', 'mechanistic_explanation', 'evidence_source',
    'observation', 'verbatim_quote', 'statement', 'hop1_evidence', 'hop2_evidence',
    'source_span', 'field', 'omitted_text', 'description', 'note', 'notes',
    'failure_mode_description', 'mechanism', 'condition', 'outcome', 'rationale',
    'quoted_threshold_or_constraint', 'threshold_description', 'effect_description', 'effect_notes',
})
GENES = frozenset('B2M CASP9 CD200 CD274 CD47 CD55 CD59 THBD CHGA CIITA CXADR CXCL10 ENTPD1 FASLG G6PC2 GAD2 GLIS3 HLA-A HLA-B HLA-C HLA-E HLA-G IAPP IFIH1 IL10 TGFB1 IL2 INS ISG15 JAK1 JAK2 MANF NLRC5 PTPN2 PTPRN RIPK1 RNLS SEC31A SLC30A8 SOCS1 STAT1 TET2 TGM2 TNFAIP3 TXNIP TYK2 SERPINB9 PD-L1 ICASP9 DDIT3 HYOU1 PCSK1 PTPN22 MAFA PDX1 NKX6-1 GCG SST UTP23 HNF1A FCGR1A IL1RN CD46 CR1 TRAC VTCN1 AIFM2 CDK1 DTYMK'.split())
MODALITIES = frozenset('CRISPR_Cas12a_Multiplex_KO CRISPR_Cas12b_Multiplex_KO BaseEdit_ABE_or_CBE_Epitope_or_Splice PrimeEdit Signal_Peptide_or_Domain_Swap Endogenous_SwapIn_KO_plus_KI SafeHarbor_KI_AAVS1_GAPDH_CLYBL Lentiviral_or_Transposon_OE Transient_mRNA_or_Surface_Tethering CRISPRi_or_shRNA_Knockdown CRISPRa_Activation SmallMolecule_Pharmacological_Modulator none NONE CRISPR_Cas9_KO CRISPR_Cas12a_KO CRISPRi_KD CRISPRa_OE Lentiviral_OE Transposon_OE HDR_KI Base_Editing Prime_Editing Pharmacologic_Inhibitor Pharmacologic_Activation Antibody_Blockade RNAi_KD KO KI Endogenous_Locus_KI_Without_KO'.split())


def is_bounded_metadata(value: object, field: str, *, bibliographic: bool = False) -> bool:
    """Exempt validated identifier values, never an arbitrary metadata key.

    Bibliographic prose has a separate bounded scope inside study_metadata;
    graph properties with those names do not inherit that scope.
    """
    if not isinstance(value,str):return False
    if field=='pmid':return re.fullmatch(r'[1-9][0-9]{0,8}',value) is not None
    if field=='pmcid':return re.fullmatch(r'PMC[1-9][0-9]{0,9}',value) is not None
    if field in {'study','hop1_study','hop2_study'}:
        return len(value)<=160 and re.fullmatch(r'PMID:[1-9][0-9]{0,8}(?: \([^\W\d_][^\x00-\x1f\x7f()]{0,120} [12][0-9]{3}\))?',value) is not None
    if field=='schema_version':return re.fullmatch(r'[0-9]{1,3}(?:\.[0-9]{1,3}){1,2}',value) is not None
    if field=='doi':return len(value)<=256 and re.fullmatch(r'10\.[0-9]{4,9}/[^\s\x00-\x1f\x7f]+',value) is not None
    if not bibliographic:return False
    if field=='citation_short':
        return len(value)<=160 and re.fullmatch(r'[^\W\d_][^\x00-\x1f\x7f()]{0,120} [12][0-9]{3}',value) is not None
    limits={'title':1000,'journal':200}
    return field in limits and 0<len(value)<=limits[field] and re.search(r'[\x00-\x1f\x7f]',value) is None


def validate_token(text: str, *, expected_pmid: str | None = None,
                   source_quote: str | None = None,
                   expected_field: str | None = None) -> bool:
    """Validate fixed metadata and, when available, the actual source digest.

    A missing private source permits an opaque reference, never a claim that its
    acquisition or scientific meaning has been independently authenticated.
    """
    if not isinstance(text, str) or len(text) > 1500:
        return False
    m = re.fullmatch(r'\[REDACTED_(?:NON_OA|CONSERVATIVE)_EXCERPT: see PMID:([0-9]{7,8}) ([A-Za-z0-9_=, .-]+)\]', text)
    if m is None or (expected_pmid is not None and m[1] != str(expected_pmid)):
        return False
    values = {}
    for part in m[2].split():
        if part.count('=') != 1:
            return False
        key, value = part.split('=', 1)
        if key in values or key not in {'field', 'mod', 'genes', 'pert', 'quote_sha256'} or not value:
            return False
        values[key] = value
    if not {'field', 'quote_sha256'} <= values.keys() or values['field'] not in FIELDS:
        return False
    if expected_field is not None and values['field'] != safe_field(expected_field):
        return False
    digest = values['quote_sha256']
    if not re.fullmatch(r'[0-9a-f]{64}', digest) or digest == '0' * 64:
        return False
    if 'genes' in values and values['genes'] != 'NONE':
        genes = values['genes'].split(',')
        if len(genes) > 32 or len(genes) != len(set(genes)) or any(g not in GENES for g in genes):
            return False
    if values.get('pert', 'NONE') not in {'GOF_OE', 'KO_LOF', 'BOTH', 'NONE'}:
        return False
    if 'mod' in values and values['mod'] not in MODALITIES:
        return False
    return source_quote is None or (isinstance(source_quote, str) and hashlib.sha256(source_quote.encode('utf-8')).hexdigest() == digest)


PUBLISHER_LICENSE_REGISTRY: dict[str, str] = {
    '17375075': 'CC_BY_NC_ND_4_0',
    '39696686': 'CC_BY_4_0',
    '42020736': 'PUBLISHER_STANDARD_NON_OA',
    '42056515': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '42749803': 'CC_BY_NC_ND_4_0',
    '2642862': 'PUBLISHER_STANDARD_NON_OA',
    '31427818': 'PUBLISHER_STANDARD_NON_OA',
    '35953586': 'CC_BY_4_0',
    '36944335': 'PUBLISHER_STANDARD_NON_OA',
    '38843830': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '39753706': 'PUBLISHER_STANDARD_NON_OA',
    '41201433': 'CC_BY_NC_ND_4_0',
    '41436438': 'CC_BY_4_0',
    '41690310': 'CC_BY_NC_4_0',
    '41764741': 'PUBLISHER_STANDARD_PENDING_PMC_EMBARGO',
    '41999746': 'PUBLISHER_STANDARD_NON_OA',
    '41218919': 'PUBLISHER_STANDARD_NON_OA',
    '41842939': 'CC_BY_4_0',
    # Wave-5 IIP-0041 (CAND-031 / EXP-028)
    '2139669': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '10480601': 'PUBLISHER_STANDARD_NON_OA',
    '18023480': 'PUBLISHER_STANDARD_NON_OA',
    '28092375': 'PUBLISHER_STANDARD_NON_OA',
    '28494868': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '34130115': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '37643018': 'CC_BY_4_0',
    '42875686': 'CC_BY_4_0',
    # Wave-5 IIP-0042 (CAND-033 / EXP-030)
    '20086230': 'CC_BY_NC_ND_4_0',
    '30012675': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '30569273': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '30967424': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '31180194': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '33632742': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '33658358': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '37861217': 'PUBLISHER_STANDARD_NON_OA',
    '39137044': 'CC_BY_4_0',
    '40598585': 'CC_BY_4_0',
    '41026533': 'CC_BY_4_0',
    '41196293': 'CC_BY_4_0',
    # Wave-5 IIP-0043 (CAND-034 / EXP-031)
    '11024144': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '17494992': 'PUBLISHER_STANDARD_NON_OA',
    '19264985': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '26061776': 'CC_BY_4_0',
    '26258815': 'CC_BY_4_0',
    '28553952': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '29514070': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '30074059': 'CC_BY_4_0',
    '30578352': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '35013114': 'CC_BY_4_0',
    '35228745': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '35883656': 'CC_BY_4_0',
    '36094518': 'CC_BY_4_0',
    '36982731': 'CC_BY_4_0',
    '37531253': 'CC_BY_NC_ND_4_0',
    '37854597': 'CC_BY_4_0',
    '38956087': 'CC_BY_4_0',
    '39715591': 'PMC_AUTHOR_MANUSCRIPT_NON_OA',
    '39915484': 'CC_BY_NC_ND_4_0',
    '41403780': 'CC_BY_4_0',
}
OPEN_ACCESS_PUBLISHER_LICENSES = frozenset({'CC_BY_4_0', 'CC_BY_NC_4_0', 'CC_BY_NC_ND_4_0', 'CC0_1_0'})


def redaction_token_prefix_for_pmid(pmid: str) -> str:
    """Separate conservative public-export redaction on CC-licensed articles from non-OA redaction."""
    if PUBLISHER_LICENSE_REGISTRY.get(str(pmid), '') in OPEN_ACCESS_PUBLISHER_LICENSES:
        return '[REDACTED_CONSERVATIVE_EXCERPT:'
    return '[REDACTED_NON_OA_EXCERPT:'


def is_redaction_token_prefix(text: object) -> bool:
    return isinstance(text, str) and (
        text.startswith('[REDACTED_NON_OA_EXCERPT:')
        or text.startswith('[REDACTED_CONSERVATIVE_EXCERPT:')
    )


def safe_field(name: str) -> str:
    return name if name in FIELDS else 'omitted_text'
