'''
Comparison of ExTRI2 with ExTRI1 and the curated resources in CollecTRI2.
Functions called in repo_to_paper.ipynb

Explanation of terms:
- human_symbol_map, scan_candidates, build_space      Space, which every later step reads
- combination_steps, tri_steps                        how far each curated TRI gets in ExTRI2's pipeline (asking PubTator3 what it lacks)
- A TRI is a row of CollecTRI2 (TF, TG). A combination is a TRI with one PMID that a resource cites for it, as a key (PMID, tf, tg).
- Curated TRIs and ExTRI2's TRIs are CollecTRI2's own rows; only what comes from outside CollecTRI2 (candidate sentences, PubTator3) is mapped into it.
- Two TRIs count as the same when they have the same TG and their TFs are of the same family (COMPLEX_OF.get(tf, tf)), as CollecTRI2 can list a TRI
of AP1 or NFKB under the complex or under a subunit.
'''

import csv
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import matplotlib.pyplot as plt
import matplotlib.ticker
import matplotlib.transforms
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy.stats import hypergeom
from statsmodels.stats.inter_rater import cohens_kappa
from statsmodels.stats.proportion import proportion_confint

TF_COL = 'Transcription Factor (Associated Gene Name)'
TG_COL = 'Target Gene (Associated Gene Name)'

# The ten curated resources, pooled in the comparison
CURATED_SOURCES = ['TRRUST', 'GEREDB', 'TFactS', 'DoRothEA_A', 'SIGNOR', 'HTRI', 'GOA', 'Pavlidis2021', 'CytReg', 'IntAct']
NTNU = 'NTNU Curated' # NTNU is shown, but left out of the pooled values

# Names in the tables and figures that differ from CollecTRI2's
DISPLAY_NAMES = {'HTRI': 'HTRIdb', NTNU: 'NTNU curated'}
# Rows of the tables, name -> sources: the ten resources pooled, each of them, and NTNU curated
POOL = 'Ten resources'
RESOURCE_ROWS = {POOL: CURATED_SOURCES, **{DISPLAY_NAMES.get(s, s): [s] for s in CURATED_SOURCES + [NTNU]}}

# Sign field of the resources with one sign per publication. DoRothEA_A gives one consensus sign per TF-TG pair, and HTRIdb and IntAct give none
SIGN_COLS = {'NTNU Curated': '[NTNU Curated] Sign', 'TRRUST': '[TRRUST] Regulation', 'GEREDB': '[GEREDB] Effect', 'TFactS': '[TFactS] Sign', 'SIGNOR': '[SIGNOR] Sign',
             'GOA': '[GOA] Sign', 'Pavlidis2021': '[Pavlidis2021] MoR', 'CytReg': '[CytReg] Activation/Repression'}
# Sign of each term of the sign fields; other terms (Unknown, empty) give none
SIGN_OF_TERM = {'UP': '+', 'ACTIVATION': '+', 'POSITIVE': '+', '+': '+', 'DOWN': '-', 'REPRESSION': '-', 'NEGATIVE': '-', '-': '-'}
# MoR from (any activation, any repression)
MOR_OF = {(True, True): 'Mixed', (True, False): 'Activation', (False, True): 'Repression', (False, False): 'Undefined'}

# Subunits of the complexes that CollecTRI2 lists as TFs, and the complex of each subunit: the family of a TF is COMPLEX_OF.get(tf, tf)
SUBUNITS = {'NFKB': ['NFKB1', 'NFKB2', 'RELA', 'RELB'], 'AP1': ['FOS', 'FOSB', 'FOSL1', 'FOSL2', 'JUN', 'JUNB', 'JUND']}
COMPLEX_OF = {s: c for c, subunits in SUBUNITS.items() for s in subunits}
# Genes that CollecTRI2 names by an older symbol than the gene table of the candidate sentences (CollecTRI2 -> gene table)
ALIAS = {'SLC9A3R1': 'NHERF1', 'SLC9A3R2': 'NHERF2', 'TDGF1': 'CRIPTO', 'CENPJ': 'CPAP', 'MT-ATP6': 'ATP6'}
# Names under which the candidate sentences or PubTator3 may record a CollecTRI2 gene, where these are not just the gene: the gene table's symbol
# for the genes of ALIAS, and the complex and all its subunits for AP1, NFKB and their subunits. Use as TEXT_NAMES.get(gene, {gene})
TEXT_NAMES = {old: {new} for old, new in ALIAS.items()} | {gene: {c, *subunits} for c, subunits in SUBUNITS.items() for gene in [c, *subunits]}

# Steps of ExTRI2's pipeline, from the furthest to the earliest: the furthest step that a curated TRI reaches in any abstract (tri_steps),
# or that a combination reaches in the abstract of its PMID (combination_steps)
IN_EXTRI2 = 'in ExTRI2'
REMOVED = 'excluded after classification'
NOT_TRI = 'never classified TRI'
ONE_ABSTRACT = 'in one abstract, never in one sentence'
NO_ABSTRACT = 'never in one abstract'
TRI_STEPS = [IN_EXTRI2, REMOVED, NOT_TRI, ONE_ABSTRACT, NO_ABSTRACT]
# Step of a TRI or combination whose TF and TG never share a sentence, until PubTator3 tells whether they are both in an abstract
NOT_IN_SENTENCE = 'never in one sentence'

# Groups of ExTRI2's combinations in the PMIDs that the resources cite (_extri2_groups)
EXTRI2_GROUPS = ['recorded', 'elsewhere', 'by none']
# How ExTRI2's MoR compares with the curated one (_mor_pairs)
MOR_COMPARISON = ['same', 'Undefined in ExTRI2', 'partial: ExTRI2 Mixed', 'partial: curated Mixed', 'opposite']
# Bins of the number of dbTF TRIs that a resource takes from a paper
PAPER_SIZE_BINS = [0, 1, 5, 20, np.inf]
PAPER_SIZE_LABELS = ['1', '2–5', '6–20', '>20']

PUBTATOR3_API = 'https://www.ncbi.nlm.nih.gov/research/pubtator3-api/'


def format_ci(k: int, n: int, digits: int = 1) -> str:
    '''Percentage k/n and its Wilson 95% confidence interval, as "55.1 (54.6–55.7)"'''
    low, high = 100 * np.array(proportion_confint(k, n, method='wilson'))
    return f"{100 * k / n:.{digits}f} ({low:.{digits}f}–{high:.{digits}f})"


# ============================== 1. Build the space ==============================

def human_symbol_map(entrez_paths: list[str], ortholog_symbols: dict[str, str]) -> dict[int, str]:
    '''Gene ID -> human symbol, as in CollecTRI2: human Gene IDs to their own symbol, mouse and rat Gene IDs to their unique human ortholog'''

    # Load the Gene ID tables (symbol and TaxID of each Gene ID)
    entrez = {}
    for path in entrez_paths:
        with open(path) as f:
            entrez.update(json.load(f))

    # Map human Gene IDs to their symbol
    human_symbol = {int(gene_id): info['Name'] for gene_id, info in entrez.items() if isinstance(info, dict) and info.get('TaxID') == '9606'}

    # Add the Gene IDs of the orthologs table that have a unique human ortholog (complexes, which have no numeric ID, are skipped)
    human_symbol.update({int(gene_id): symbol for gene_id, symbol in ortholog_symbols.items() if isinstance(symbol, str) and gene_id.isdigit()})
    return human_symbol


def scan_candidates(raw_ExTRI2_p: str, chunksize: int = 3_000_000) -> tuple[set[str], pd.DataFrame, pd.DataFrame]:
    '''
    One pass over all candidate sentences (results/ExTRI2.tsv, 11 GB; takes several minutes), read in chunks of chunksize rows. Returns:
    - candidate_PMIDs: the PMIDs with candidate sentences
    - candidates: (PMID, TF Id, IG Id, score), the highest TRI score of each TF Id-TG Id pair in each abstract
    - left_out: (TF Id, IG Id, is_TRI) of the sentences not in candidates, which still place a TRI in a pipeline step: documents identified by a
      PMC ID, which no curated resource cites, and mentions normalized to several Gene IDs (";"), which cannot be mapped to one human gene
    Quotation marks are read as ordinary text: a sentence starting with one was otherwise read as a quoted field running over the next lines
    '''
    candidate_PMIDs, parts, left_out = set(), [], []
    for chunk in pd.read_csv(raw_ExTRI2_p, sep='\t', header=1, chunksize=chunksize, keep_default_na=False, dtype=str, quoting=csv.QUOTE_NONE,
                             usecols=['#SentenceID', 'TF Id', 'IG Id', 'Valid score']):
        # Get the PMID and the TRI score of each sentence
        chunk['PMID'] = chunk['#SentenceID'].str.split(':', n=2).str[1]
        chunk['score'] = chunk['Valid score'].astype(float)
        candidate_PMIDs.update(chunk['PMID'])

        # Set aside the TF-TG pairs of the sentences that cannot be mapped to one human gene pair, with whether they were classified TRI
        PMC_m = chunk['PMID'].str.startswith('PMC')
        several_ids_m = chunk['TF Id'].str.contains(';') | chunk['IG Id'].str.contains(';')
        left_out.append(chunk.loc[PMC_m | several_ids_m, ['TF Id', 'IG Id']].assign(is_TRI=chunk['score'] > 0.5).drop_duplicates())

        # Keep the highest score of each TF-TG pair in each abstract, among the other sentences. TGs that PubTator3 did not normalize
        # (empty, or "None", e.g. circRNAs) are removed by post-processing
        chunk = chunk[~PMC_m & ~several_ids_m & ~chunk['IG Id'].isin(['', 'None'])]
        chunk = chunk.astype({'PMID': 'int64', 'TF Id': 'int64', 'IG Id': 'int64'})
        parts.append(chunk.groupby(['PMID', 'TF Id', 'IG Id'], sort=False, as_index=False)['score'].max())

    # Merge the chunks, keeping the highest score again for the few abstracts split between two chunks
    candidates = pd.concat(parts).groupby(['PMID', 'TF Id', 'IG Id'], as_index=False)['score'].max()
    return candidate_PMIDs, candidates, pd.concat(left_out).drop_duplicates()


@dataclass
class Space:
    '''Everything the analyses read, in CollecTRI2's gene space (human symbols)'''
    collectri2_df: pd.DataFrame
    extri1_high_df: pd.DataFrame
    dbTFs: set[str]
    training_PMIDs: set[int]
    tris: dict[str, set]           # Source -> its TRIs (tf, tg), all TF types
    db_tris: dict[str, set]        # Source -> its dbTF TRIs
    extri2_fam_tris: set           # ExTRI2's TRIs at the family level: (family of the TF, tg)
    combinations: pd.DataFrame     # Curated dbTF combinations of the ten resources and NTNU curated: (source, PMID, tf, tg)
    signs: dict                    # (source, PMID, tf, tg) -> signs (+, -) that the resource gives for that PMID, possibly none
    extri2_rows: pd.DataFrame      # dbTF rows of ExTRI2, with their PMIDs and signs
    extri2_mor: dict               # (PMID, tf, tg) -> (activation, repression) of ExTRI2, in the PMIDs that the resources cite
    extri2_fam: dict               # The same at the family level: (PMID, family of the TF, tg) -> (activation, repression)
    candidates: pd.DataFrame       # (PMID, tf, tg, is_TRI) in all PMIDs
    pairs_in_sentence: set         # TF-TG pairs in one candidate sentence of any abstract, including the sentences left out of the candidates
    pairs_classified: set          # ... and classified TRI in one


def _curated_combinations(collectri2_df: pd.DataFrame, dbTFs: set[str]) -> tuple[pd.DataFrame, dict]:
    '''Curated dbTF combinations of the ten resources and NTNU curated, (source, PMID, tf, tg), and the signs that each resource gives for each PMID'''

    # One row per PMID that a resource cites for a TRI. PMIDs are separated by ";" or "|"; other references, e.g. pazar_ABS in TFactS, are skipped
    parts = []
    for source in CURATED_SOURCES + [NTNU]:
        cited_m = collectri2_df[f'[{source}] present'].notna() & collectri2_df[f'[{source}] PMID'].notna()
        d = collectri2_df.loc[cited_m, [TF_COL, TG_COL, f'[{source}] PMID']]
        d = d.assign(PMID=d[f'[{source}] PMID'].str.split(r'[;|]')).explode('PMID')
        d = d[d['PMID'].str.strip().str.isdigit()]
        parts.append(pd.DataFrame({'source': source, 'PMID': d['PMID'].str.strip().astype('int64'), 'tf': d[TF_COL], 'tg': d[TG_COL]}))
    combinations = pd.concat(parts)
    combinations = combinations[combinations['tf'].isin(dbTFs)].drop_duplicates().reset_index(drop=True)

    # Signs of each resource for each PMID. The sign field and the PMIDs are both "|"-separated, one group per publication: the i-th sign belongs to
    # the i-th group of PMIDs (";"-separated). If their numbers differ, every PMID gets all the signs
    signs = {}
    for source, col in SIGN_COLS.items():
        cited_m = collectri2_df[f'[{source}] present'].notna() & collectri2_df[f'[{source}] PMID'].notna()
        for tf, tg, value, pmids in collectri2_df.loc[cited_m, [TF_COL, TG_COL, col, f'[{source}] PMID']].itertuples(index=False):
            values = value.split('|') if isinstance(value, str) else []
            pmid_groups = pmids.split('|')
            for i, pmid_group in enumerate(pmid_groups):
                group_values = [values[i]] if len(values) == len(pmid_groups) else values
                group_signs = {SIGN_OF_TERM[v.strip().upper()] for v in group_values if v.strip().upper() in SIGN_OF_TERM}
                for pmid in pmid_group.split(';'):
                    if pmid.strip().isdigit():
                        key = (source, int(pmid), tf, tg)
                        signs[key] = signs.get(key, frozenset()) | group_signs
    return combinations, signs


def _extri2_mor(collectri2_df: pd.DataFrame, dbTFs: set[str], cited_PMIDs: set[int]) -> tuple[pd.DataFrame, dict, dict]:
    '''
    ExTRI2's dbTF rows, and the MoR of each of its combinations in the cited PMIDs, as (activation, repression): activation if any of its sentences
    is UP, repression if any is DOWN. Returns (rows, MoR by (PMID, tf, tg), MoR by (PMID, family of the TF, tg))
    '''
    # Get ExTRI2's dbTF rows; their PMID and sign fields have one entry per sentence
    extri2_rows = collectri2_df.loc[collectri2_df['[ExTRI2] present'].notna() & collectri2_df[TF_COL].isin(dbTFs),
                                    [TF_COL, TG_COL, '[ExTRI2] PMID', '[ExTRI2] Sign']]

    # MoR of each combination in the cited PMIDs
    extri2_mor = {}
    for tf, tg, pmids, sentence_signs in extri2_rows.itertuples(index=False):
        for pmid, sign in zip(pmids.split('|'), str(sentence_signs).split('|')):
            if pmid.isdigit() and int(pmid) in cited_PMIDs:
                act, rep = extri2_mor.get((int(pmid), tf, tg), (False, False))
                extri2_mor[(int(pmid), tf, tg)] = (act or sign == 'UP', rep or sign == 'DOWN')

    # Merge the MoR of the members of each family
    extri2_fam = {}
    for (pmid, tf, tg), (act, rep) in extri2_mor.items():
        key = (pmid, COMPLEX_OF.get(tf, tf), tg)
        fam_act, fam_rep = extri2_fam.get(key, (False, False))
        extri2_fam[key] = (fam_act or act, fam_rep or rep)
    return extri2_rows, extri2_mor, extri2_fam


def _candidate_pairs(candidates: pd.DataFrame, left_out: pd.DataFrame, human_symbol: dict[int, str]) -> tuple[pd.DataFrame, set, set]:
    '''
    The candidates in human symbols, (PMID, tf, tg, is_TRI) with one row per pair and abstract, and the TF-TG pairs that share a candidate sentence
    of any abstract, and those classified TRI in one, including the sentences left out of the candidates
    '''
    # Map the Gene IDs to human symbols, dropping the pairs with a gene that has none, and repeat the pairs of AP1 and NFKB subunits under the complex
    cand = candidates.assign(tf=candidates['TF Id'].map(human_symbol), tg=candidates['IG Id'].map(human_symbol)).dropna(subset=['tf', 'tg'])
    cand = pd.concat([cand, cand[cand['tf'].isin(COMPLEX_OF)].assign(tf=lambda d: d['tf'].map(COMPLEX_OF))])

    # One row per pair and abstract (several Gene IDs can map to one symbol), classified TRI if its highest score is above 0.5
    cand = cand.groupby(['PMID', 'tf', 'tg'])['score'].max().gt(0.5).rename('is_TRI').reset_index()
    pairs_in_sentence = set(zip(cand['tf'], cand['tg']))
    pairs_classified = set(zip(cand.loc[cand['is_TRI'], 'tf'], cand.loc[cand['is_TRI'], 'tg']))

    # Add the pairs of the left-out sentences: a mention normalized to several Gene IDs gives a pair for each, with the complex of any subunit
    def symbols(ids: str) -> set:
        found = {human_symbol[int(x)] for x in ids.split(';') if x.strip().isdigit() and int(x) in human_symbol}
        return found | {COMPLEX_OF[s] for s in found if s in COMPLEX_OF}

    for tf_ids, tg_ids, is_TRI in left_out[['TF Id', 'IG Id', 'is_TRI']].itertuples(index=False):
        pairs = {(tf, tg) for tf in symbols(tf_ids) for tg in symbols(tg_ids)}
        pairs_in_sentence |= pairs
        if is_TRI:
            pairs_classified |= pairs
    return cand, pairs_in_sentence, pairs_classified


def build_space(collectri2_df: pd.DataFrame, extri1_high_df: pd.DataFrame, candidates: pd.DataFrame, left_out: pd.DataFrame,
                human_symbol: dict[int, str], dbTFs: set[str], training_PMIDs: set[int]) -> Space:
    '''Bring all sources into CollecTRI2's gene space: the TRIs and combinations of each source, ExTRI2's MoR, and the pairs of the candidate sentences'''

    # TRIs of each source (all TF types), and their dbTF TRIs
    rows = collectri2_df.set_index([TF_COL, TG_COL])
    tris = {s: set(rows.index[rows[f'[{s}] present'].notna()]) for s in CURATED_SOURCES + [NTNU, 'ExTRI2']}
    db_tris = {s: {tri for tri in tris[s] if tri[0] in dbTFs} for s in tris}

    # Curated combinations and their signs, ExTRI2's MoR in the PMIDs they cite, and the pairs of the candidate sentences
    combinations, signs = _curated_combinations(collectri2_df, dbTFs)
    extri2_rows, extri2_mor, extri2_fam = _extri2_mor(collectri2_df, dbTFs, set(combinations['PMID']))
    cand, pairs_in_sentence, pairs_classified = _candidate_pairs(candidates, left_out, human_symbol)

    return Space(collectri2_df=collectri2_df, extri1_high_df=extri1_high_df, dbTFs=dbTFs, training_PMIDs=training_PMIDs, tris=tris, db_tris=db_tris,
                 extri2_fam_tris={(COMPLEX_OF.get(tf, tf), tg) for tf, tg in tris['ExTRI2']}, combinations=combinations, signs=signs,
                 extri2_rows=extri2_rows, extri2_mor=extri2_mor, extri2_fam=extri2_fam, candidates=cand, pairs_in_sentence=pairs_in_sentence,
                 pairs_classified=pairs_classified)


# ============================== 2. PubTator3 ==============================

def _get_json(url: str, attempts: int = 12) -> dict | None:
    '''JSON answer of PubTator3, retrying when it throttles or fails; None if it never answers'''

    for attempt in range(attempts):
        try:
            with urllib.request.urlopen(url, timeout=120) as response:
                answer = json.loads(response.read().decode())
            time.sleep(1.2)
            return answer
        except urllib.error.HTTPError as e:
            # Throttled (429) or a server error: try again. Other client errors will not go away
            if e.code != 429 and e.code < 500:
                return None
        except Exception:
            # Timeouts, dropped connections, truncated answers: try again
            pass

        # Wait longer after each failure
        time.sleep(1.2 + 3 * attempt)
    return None


def _fetch_abstract_annotations(PMIDs: set[int], results_p: str) -> dict[int, tuple[set[int], bool] | None]:
    '''
    PMID -> (Gene IDs that PubTator3 annotates in its title or abstract, whether it has an abstract), or None if PubTator3 does not return it.
    Fetches only the PMIDs not in results_p yet, 100 per request, and adds them to it. Returns every PMID of results_p
    '''
    # Read the records fetched before
    os.makedirs(os.path.dirname(results_p), exist_ok=True)
    records = []
    if os.path.exists(results_p):
        with open(results_p) as f:
            records = [json.loads(line) for line in f]
    todo = sorted(set(PMIDs) - {r['pmid'] for r in records})

    with open(results_p, 'a') as out:
        for i in range(0, len(todo), 100):
            # Fetch the next 100 PMIDs. A failed request stays out of the file, so that the next run tries it again
            batch = todo[i:i + 100]
            answer = _get_json(f"{PUBTATOR3_API}publications/export/biocjson?pmids={','.join(map(str, batch))}")
            if answer is None:
                continue
            docs = {int(doc['pmid']): doc for doc in answer.get('PubTator3', [])}

            # One record per PMID: whether it was returned, the Gene IDs annotated in its title and abstract, and whether it has an abstract
            for pmid in batch:
                record = {'pmid': pmid, 'returned': pmid in docs, 'genes': [], 'has_abstract': False}
                for passage in docs.get(pmid, {}).get('passages', []):
                    kind = passage['infons'].get('type', '')
                    if kind not in ('title', 'abstract'):
                        continue
                    record['has_abstract'] |= kind == 'abstract' and len(passage.get('text', '')) > 0
                    for annotation in passage['annotations']:
                        if annotation['infons'].get('type') == 'Gene':
                            record['genes'] += [g for g in str(annotation['infons'].get('identifier', '')).split(';') if g.isdigit()]
                out.write(json.dumps(record) + '\n')
                records.append(record)
            out.flush()

    return {r['pmid']: (set(map(int, r['genes'])), r['has_abstract']) if r['returned'] else None for r in records}


def _fetch_pair_counts(pairs: list[tuple[str, str]], results_p: str) -> dict[tuple[str, str], int]:
    '''
    (family of the TF, tg) -> number of titles or abstracts in which the PubTator3 search finds both genes. For AP1 and NFKB, the subunits are searched
    one by one until one is found with the TG, and the count is that subunit's. Fetches only the pairs not in results_p yet, three at a time, and adds
    them to it; a pair whose search fails stays out of it, so that the next run tries it again. Returns every pair of results_p
    '''

    def search(pair: tuple[str, str]) -> dict | None:
        # Search the TF (or each subunit, until one is found) with the TG; None if a search fails before one is found. In PubTator3's entity IDs,
        # hyphens become underscores (@GENE_HLA_E for HLA-E; with the hyphen the search returns 0)
        tf, tg = pair
        total, failed = 0, False
        for member in SUBUNITS.get(tf, [tf]):
            query = urllib.parse.urlencode({'text': f"@GENE_{member.replace('-', '_')} AND @GENE_{tg.replace('-', '_')}", 'sections': 'title,abstract'})
            answer = _get_json(f'{PUBTATOR3_API}search/?{query}')
            if answer is None or 'count' not in answer:
                failed = True
                continue
            total += answer['count']
            if total > 0:
                failed = False
                break
        return None if failed else {'tf': tf, 'tg': tg, 'count': total}

    # Read the counts fetched before
    os.makedirs(os.path.dirname(results_p), exist_ok=True)
    records = []
    if os.path.exists(results_p):
        with open(results_p) as f:
            records = [json.loads(line) for line in f]
    done = {(r['tf'], r['tg']) for r in records}

    # Search the others three at a time, writing each count as it comes
    with open(results_p, 'a') as out, ThreadPoolExecutor(3) as pool:
        for record in pool.map(search, [pair for pair in pairs if pair not in done]):
            if record is not None:
                out.write(json.dumps(record) + '\n')
                out.flush()
                records.append(record)

    return {(r['tf'], r['tg']): r['count'] for r in records}


# ============================== 3. Where is each curated TRI lost? ==============================

def combination_steps(space: Space, human_symbol: dict[int, str], all_human_genes: pd.DataFrame, annotations_p: str) -> pd.DataFrame:
    '''
    Curated combinations (source, PMID, tf, tg) with:
    - step: the furthest step it reaches in the abstract of its PMID (TRI_STEPS). For those whose TF and TG never share a candidate sentence of it,
      in one abstract or never in one abstract, from the genes that PubTator3 annotates in it (fetched into annotations_p)
    - in_extri2, one_sentence, both_in_abstract: whether it is in ExTRI2, whether its TF and TG share a candidate sentence of the abstract, and
      whether they are both in it (in one sentence, or both annotated)
    - where, for those never in one sentence: both, only the TF, only the TG, neither, title only (no abstract), or abstract not returned
    - TRIs_from_paper: the number of dbTF TRIs that its resource takes from that paper
    '''
    # Get whether each TF-TG pair of the cited abstracts was classified TRI
    cited = space.candidates[space.candidates['PMID'].isin(set(space.combinations['PMID']))]
    cand_is_TRI = cited.set_index(['PMID', 'tf', 'tg'])['is_TRI'].to_dict()

    # Furthest step of each combination in the sentences of its abstract
    steps = []
    for pmid, tf, tg in zip(space.combinations['PMID'], space.combinations['tf'], space.combinations['tg']):
        # In ExTRI2, under any member of the TF's family
        if (pmid, COMPLEX_OF.get(tf, tf), tg) in space.extri2_fam:
            steps.append(IN_EXTRI2)
            continue
        # Otherwise, the classification of the pairs that may name this TRI in the sentences of that abstract
        is_TRI = [cand_is_TRI[(pmid, a, b)] for a in TEXT_NAMES.get(tf, {tf}) for b in TEXT_NAMES.get(tg, {tg}) if (pmid, a, b) in cand_is_TRI]
        if not is_TRI:
            steps.append(NOT_IN_SENTENCE)
        elif any(is_TRI):
            steps.append(REMOVED)
        else:
            steps.append(NOT_TRI)

    combos = space.combinations.assign(step=steps)
    combos['in_extri2'] = combos['step'] == IN_EXTRI2
    combos['one_sentence'] = combos['step'] != NOT_IN_SENTENCE
    combos['TRIs_from_paper'] = combos.groupby(['source', 'PMID'])['tf'].transform('size')

    # Get the genes that PubTator3 annotates in the abstracts of those never in one sentence. Stop if a fetch failed: those PMIDs stay out of the
    # file, so that the next run tries them again
    PMIDs = set(combos.loc[~combos['one_sentence'], 'PMID'])
    annotations = _fetch_abstract_annotations(PMIDs, annotations_p)
    missing = PMIDs - set(annotations)
    if missing:
        raise ValueError(f"{len(missing):,} PMIDs have no PubTator3 annotations yet (their fetch failed): run again")

    # Symbols of the annotated Gene IDs: all human genes, then the human symbols of the candidate sentences
    gene_symbol = {int(i): s for i, s in zip(all_human_genes['NCBI GeneID'], all_human_genes['Symbol']) if str(i).isdigit()}
    gene_symbol.update(human_symbol)

    def where(pmid: int, tf: str, tg: str) -> str:
        if annotations[pmid] is None:
            return 'abstract not returned'
        ids, has_abstract = annotations[pmid]
        if not has_abstract:
            return 'title only'
        # Whether any name of the TF and of the TG is among the annotated genes
        genes = {gene_symbol[i] for i in ids if i in gene_symbol}
        has_tf, has_tg = bool(TEXT_NAMES.get(tf, {tf}) & genes), bool(TEXT_NAMES.get(tg, {tg}) & genes)
        if has_tf and has_tg:
            return 'both'
        if has_tf:
            return 'only the TF'
        if has_tg:
            return 'only the TG'
        return 'neither'

    # Where the TF and the TG stand in the abstract, and the furthest step of those never in one sentence
    combos['where'] = [None if one else where(p, a, b) for one, p, a, b in zip(combos['one_sentence'], combos['PMID'], combos['tf'], combos['tg'])]
    combos['both_in_abstract'] = combos['one_sentence'] | (combos['where'] == 'both')
    combos.loc[~combos['one_sentence'], 'step'] = np.where(combos.loc[~combos['one_sentence'], 'where'] == 'both', ONE_ABSTRACT, NO_ABSTRACT)
    return combos


def tri_steps(space: Space, pair_counts_p: str) -> dict[tuple, str]:
    '''
    Curated dbTF TRI -> the furthest step it reaches in any abstract (TRI_STEPS). For those whose TF and TG never share a candidate sentence, the
    PubTator3 search (fetched into pair_counts_p) tells whether any title or abstract has both
    '''
    # Furthest step from the candidate sentences
    steps = {}
    for tf, tg in set().union(*(space.db_tris[s] for s in CURATED_SOURCES + [NTNU])):
        pairs = [(a, b) for a in TEXT_NAMES.get(tf, {tf}) for b in TEXT_NAMES.get(tg, {tg})]
        if (COMPLEX_OF.get(tf, tf), tg) in space.extri2_fam_tris:
            steps[(tf, tg)] = IN_EXTRI2
        elif any(p in space.pairs_classified for p in pairs):
            steps[(tf, tg)] = REMOVED
        elif any(p in space.pairs_in_sentence for p in pairs):
            steps[(tf, tg)] = NOT_TRI
        else:
            steps[(tf, tg)] = NOT_IN_SENTENCE

    # Search PubTator3 for the others, at the family level. Stop if a search failed: those pairs stay out of the file, so that the next run tries them
    never = [(tf, tg) for (tf, tg), step in steps.items() if step == NOT_IN_SENTENCE]
    pairs = sorted({(COMPLEX_OF.get(tf, tf), tg) for tf, tg in never})
    counts = _fetch_pair_counts(pairs, pair_counts_p)
    missing = set(pairs) - set(counts)
    if missing:
        raise ValueError(f"{len(missing):,} TF-TG pairs have no PubTator3 count yet (their search failed): run again")

    # In one abstract if a title or abstract has both genes
    for tf, tg in never:
        steps[(tf, tg)] = ONE_ABSTRACT if counts[(COMPLEX_OF.get(tf, tf), tg)] > 0 else NO_ABSTRACT
    return steps


# ============================== 4. Analyses and tables ==============================

def _unique_combinations(combos: pd.DataFrame, sources: list[str]) -> pd.DataFrame:
    '''Combinations of the sources, each once; TRIs_from_paper is the smallest over the sources'''
    c = combos[combos['source'].isin(sources)]
    unique = c.drop_duplicates(['PMID', 'tf', 'tg']).set_index(['PMID', 'tf', 'tg'])[['step', 'in_extri2', 'one_sentence', 'where', 'both_in_abstract']]
    unique['TRIs_from_paper'] = c.groupby(['PMID', 'tf', 'tg'])['TRIs_from_paper'].min()
    return unique.reset_index()


def _extri2_groups(space: Space, sources: list[str]) -> dict[tuple, str]:
    '''
    ExTRI2's combinations in the PMIDs that the sources cite -> how the sources record it:
    - recorded: for that PMID, under any member of the TF's family
    - elsewhere: not for that PMID, but one of the ten resources has the TRI (any PMID)
    - by none: none of the ten resources has the TRI
    '''
    # Get the PMIDs that the sources cite and the combinations they record, at the family level
    c = space.combinations[space.combinations['source'].isin(sources)]
    PMIDs = set(c['PMID'])
    recorded = {(pmid, COMPLEX_OF.get(tf, tf), tg) for pmid, tf, tg in zip(c['PMID'], c['tf'], c['tg'])}

    # Get the TRIs of the ten resources (all TF types), at the family level
    curated_fam_tris = {(COMPLEX_OF.get(tf, tf), tg) for s in CURATED_SOURCES for tf, tg in space.tris[s]}

    groups = {}
    for pmid, tf, tg in space.extri2_mor:
        if pmid not in PMIDs:
            continue
        if (pmid, COMPLEX_OF.get(tf, tf), tg) in recorded:
            groups[(pmid, tf, tg)] = 'recorded'
        elif (COMPLEX_OF.get(tf, tf), tg) in curated_fam_tris:
            groups[(pmid, tf, tg)] = 'elsewhere'
        else:
            groups[(pmid, tf, tg)] = 'by none'
    return groups


def _mor_pairs(space: Space, combos: pd.DataFrame, sources: list[str]) -> pd.DataFrame:
    '''Curated and ExTRI2's MoR of the combinations of the sources in ExTRI2 that a resource signs for that PMID, and how they compare (MOR_COMPARISON)'''

    # Get the signs that the resources with signs give to each combination
    c = combos[combos['source'].isin(sources) & combos['source'].isin(SIGN_COLS)]
    signs = {}
    for source, pmid, tf, tg in zip(c['source'], c['PMID'], c['tf'], c['tg']):
        signs[(pmid, tf, tg)] = signs.get((pmid, tf, tg), frozenset()) | space.signs.get((source, pmid, tf, tg), frozenset())

    # Pair the curated MoR with ExTRI2's (at the family level) for the signed combinations in ExTRI2
    u = _unique_combinations(combos, sources)
    found = u[u['in_extri2']]
    rows = []
    for pmid, tf, tg in zip(found['PMID'], found['tf'], found['tg']):
        if signs.get((pmid, tf, tg)):
            curated = MOR_OF[('+' in signs[(pmid, tf, tg)], '-' in signs[(pmid, tf, tg)])]
            rows.append((curated, MOR_OF[space.extri2_fam[(pmid, COMPLEX_OF.get(tf, tf), tg)]]))
    pairs = pd.DataFrame(rows, columns=['curated', 'extri2'])

    # How they compare: Undefined in ExTRI2, same, opposite (activation against repression), or a partial match (Mixed against activation or
    # repression), split by the side that is Mixed
    categories = []
    for curated, extri2 in zip(pairs['curated'], pairs['extri2']):
        if extri2 == 'Undefined':
            categories.append('Undefined in ExTRI2')
        elif curated == extri2:
            categories.append('same')
        elif {curated, extri2} == {'Activation', 'Repression'}:
            categories.append('opposite')
        else:
            categories.append('partial: ExTRI2 Mixed' if extri2 == 'Mixed' else 'partial: curated Mixed')
    pairs['category'] = categories
    return pairs


def source_overlap(space: Space) -> pd.DataFrame:
    '''% of the dbTF TRIs of the row source that are also in the column source, at the family level'''
    sources = ['ExTRI2'] + CURATED_SOURCES + [NTNU]
    fam_tris = {s: {(COMPLEX_OF.get(tf, tf), tg) for tf, tg in space.db_tris[s]} for s in sources}

    names = [DISPLAY_NAMES.get(s, s) for s in sources]
    overlap = pd.DataFrame(index=names, columns=names, dtype=float)
    for row in sources:
        for col in sources:
            shared = sum((COMPLEX_OF.get(tf, tf), tg) in fam_tris[col] for tf, tg in space.db_tris[row])
            overlap.loc[DISPLAY_NAMES.get(row, row), DISPLAY_NAMES.get(col, col)] = 100 * shared / len(space.db_tris[row])
    return overlap


def tris_with_pmid(space: Space) -> pd.DataFrame:
    '''For each resource: its dbTF TRIs, how many of them (and %) come with at least one PMID that it cites, and how many PMIDs it cites for them'''
    rows = {}
    for name, sources in RESOURCE_ROWS.items():
        # dbTF TRIs of the sources, and their combinations
        tris = set().union(*(space.db_tris[s] for s in sources))
        combinations = space.combinations[space.combinations['source'].isin(sources)]

        # TRIs with at least one combination
        with_pmid = set(zip(combinations['tf'], combinations['tg']))
        rows[name] = {
            'dbTF TRIs': len(tris),
            'with a PMID': len(with_pmid),
            'with a PMID %': round(100 * len(with_pmid) / len(tris), 1),
            'PMIDs': combinations['PMID'].nunique(),
        }

    # Counts as whole numbers
    return pd.DataFrame(rows).T.astype({'dbTF TRIs': int, 'with a PMID': int, 'PMIDs': int})


def combination_recall(combos: pd.DataFrame) -> pd.DataFrame:
    '''
    For each resource: its combinations and how many of them ExTRI2 contains (% with 95% CI), of all, of those whose TF and TG are both in the
    abstract, and of those whose TF and TG share a candidate sentence of it
    '''
    rows = {}
    for name, sources in RESOURCE_ROWS.items():
        u = _unique_combinations(combos, sources)
        n = len(u)
        found = u['in_extri2'].sum()
        both = u['both_in_abstract'].sum()
        one = u['one_sentence'].sum()
        classified = found + (u['step'] == REMOVED).sum()
        rows[name] = {
            'combinations': n,
            'in ExTRI2': found,
            'in ExTRI2 %': format_ci(found, n),
            'both in abstract': both,
            'both in abstract, of all %': round(100 * both / n, 1),
            'in ExTRI2, of both in abstract %': format_ci(found, both),
            'one sentence': one,
            'one sentence, of all %': round(100 * one / n, 1),
            'in ExTRI2, of one sentence %': format_ci(found, one),
            'classified TRI, of all %': round(100 * classified / n, 1),
        }
    return pd.DataFrame(rows).T


def training_check(space: Space, combos: pd.DataFrame) -> dict:
    '''
    The comparison without the abstracts that contain a training sentence (ten resources pooled): % of the curated combinations in ExTRI2, and %
    of ExTRI2's combinations that the resources record for that PMID, with all abstracts and without those
    '''
    # Curated combinations in ExTRI2
    u = _unique_combinations(combos, CURATED_SOURCES)
    training_m = u['PMID'].isin(space.training_PMIDs)
    kept = u[~training_m]

    # ExTRI2's combinations recorded for that PMID
    groups = _extri2_groups(space, CURATED_SOURCES)
    recorded = [g == 'recorded' for g in groups.values()]
    kept_recorded = [g == 'recorded' for key, g in groups.items() if key[0] not in space.training_PMIDs]

    return {
        'combinations left': len(kept),
        'combinations left out %': round(100 * training_m.mean(), 1),
        'in ExTRI2 %, all': round(100 * u['in_extri2'].mean(), 1),
        'in ExTRI2 %, without': round(100 * kept['in_extri2'].mean(), 1),
        'recorded %, all': round(100 * sum(recorded) / len(recorded), 1),
        'recorded %, without': round(100 * sum(kept_recorded) / len(kept_recorded), 1),
    }


def tris_by_furthest_step(space: Space, steps: dict[tuple, str]) -> pd.DataFrame:
    '''Curated dbTF TRIs of each resource, and how many of them reach each step of TRI_STEPS in any abstract'''
    rows = {}
    for name, sources in RESOURCE_ROWS.items():
        tris = set().union(*(space.db_tris[s] for s in sources))
        counts = pd.Series([steps[tri] for tri in tris]).value_counts().reindex(TRI_STEPS, fill_value=0)
        rows[name] = {'dbTF TRIs': len(tris), **counts.to_dict()}
    return pd.DataFrame(rows).T


def by_paper_size(combos: pd.DataFrame) -> pd.DataFrame:
    '''Ten resources pooled, by the number of dbTF TRIs that a resource takes from the paper: combinations, % in ExTRI2, % with TF and TG in the abstract'''
    u = _unique_combinations(combos, CURATED_SOURCES)
    paper_size = pd.cut(u['TRIs_from_paper'], PAPER_SIZE_BINS, labels=PAPER_SIZE_LABELS)
    table = u.groupby(paper_size, observed=True).agg(**{'combinations': ('PMID', 'size'), 'in ExTRI2 %': ('in_extri2', 'mean'),
                                                       'both in abstract %': ('both_in_abstract', 'mean')})
    table[['in ExTRI2 %', 'both in abstract %']] = (100 * table[['in ExTRI2 %', 'both in abstract %']]).round(1)
    return table


def paper_size_by_resource(combos: pd.DataFrame) -> pd.DataFrame:
    '''For each resource: % of its combinations by the number of dbTF TRIs that it takes from the paper (the groups of by_paper_size)'''
    rows = {}
    for name, sources in RESOURCE_ROWS.items():
        # Group the combinations by the number of TRIs taken from their paper
        u = _unique_combinations(combos, sources)
        paper_size = pd.cut(u['TRIs_from_paper'], PAPER_SIZE_BINS, labels=PAPER_SIZE_LABELS)

        # % of the combinations in each group
        rows[name] = (100 * paper_size.value_counts(normalize=True, sort=False)).round(1)
    return pd.DataFrame(rows).T


def extri2_side(space: Space) -> pd.DataFrame:
    '''
    For each resource, ExTRI2's combinations in the PMIDs it cites: how many, and % that it records for that PMID, that it records or another of
    the ten has (any PMID), that the ten have only for another PMID, that it does not record for that PMID, and that none of the ten has
    '''
    rows = {}
    for name, sources in RESOURCE_ROWS.items():
        counts = pd.Series(_extri2_groups(space, sources)).value_counts().reindex(EXTRI2_GROUPS, fill_value=0)
        n = counts.sum()
        rows[name] = {
            'ExTRI2 combinations': n,
            'recorded for that PMID': counts['recorded'],
            'recorded %': format_ci(counts['recorded'], n),
            'recorded, or a TRI of the ten %': format_ci(counts['recorded'] + counts['elsewhere'], n),
            'a TRI of the ten, not for that PMID %': round(100 * counts['elsewhere'] / n, 1),
            'not recorded for that PMID %': round(100 * (n - counts['recorded']) / n, 1),
            'TRI of none of the ten %': round(100 * counts['by none'] / n, 1),
        }
    return pd.DataFrame(rows).T


def unrecorded_support(space: Space) -> pd.DataFrame:
    '''
    Support in ExTRI2 of its combinations in the cited PMIDs, by group of _extri2_groups (ten resources): % found in only one sentence of that
    abstract, % whose TRI ExTRI2 finds in no other abstract, and the number of combinations n
    '''
    groups = _extri2_groups(space, CURATED_SOURCES)

    # Count the sentences of each combination and get the abstracts of each TRI, at the family level. The rows of the members of AP1 and NFKB
    # repeat sentences, so a combination keeps the count of the member row with the most
    sentences, abstracts = {}, {}
    for tf, tg, pmids, _ in space.extri2_rows.itertuples(index=False):
        PMIDs = [int(p) for p in pmids.split('|') if p.isdigit()]
        abstracts.setdefault((COMPLEX_OF.get(tf, tf), tg), set()).update(PMIDs)
        for pmid, n in Counter(PMIDs).items():
            key = (pmid, COMPLEX_OF.get(tf, tf), tg)
            sentences[key] = max(sentences.get(key, 0), n)

    # Get whether each combination has only one sentence, and whether its TRI is in no other abstract
    df = pd.DataFrame([{'group': kind,
                        'one sentence of that abstract': sentences.get((pmid, COMPLEX_OF.get(tf, tf), tg), 0) <= 1,
                        'in no other abstract': len(abstracts.get((COMPLEX_OF.get(tf, tf), tg), ())) <= 1} for (pmid, tf, tg), kind in groups.items()])

    # % of each, and number of combinations, per group
    table = df.groupby('group').mean().mul(100).round(1).join(df['group'].value_counts().rename('n'))
    return table.loc[EXTRI2_GROUPS]


def mor_agreement(space: Space, combos: pd.DataFrame) -> pd.DataFrame:
    '''
    For each resource, the combinations in ExTRI2 for which it gives a sign for that PMID: how many, % with the same MoR, opposite, partial match
    and Undefined in ExTRI2, and the partial matches split by the side that is Mixed
    '''
    rows = {}
    for name, sources in RESOURCE_ROWS.items():
        counts = _mor_pairs(space, combos, sources)['category'].value_counts().reindex(MOR_COMPARISON, fill_value=0)
        n = counts.sum()
        if n == 0:
            rows[name] = {'compared': 0}
            continue
        shares = {'same': counts['same'], 'opposite': counts['opposite'], 'partial': counts['partial: ExTRI2 Mixed'] + counts['partial: curated Mixed'],
                  'Undefined in ExTRI2': counts['Undefined in ExTRI2']}
        rows[name] = {'compared': n, **{f'{k} %': round(100 * v / n, 1) for k, v in shares.items()},
                      'partial: ExTRI2 Mixed': counts['partial: ExTRI2 Mixed'], 'partial: curated Mixed': counts['partial: curated Mixed']}
    return pd.DataFrame(rows).T


def mor_kappa(space: Space, combos: pd.DataFrame) -> tuple[float, float, float]:
    '''Cohen's kappa of the curated MoR and ExTRI2's, with its 95% CI, ten resources pooled. Undefined in ExTRI2 counts as a disagreement'''
    pairs = _mor_pairs(space, combos, CURATED_SOURCES)
    labels = ['Activation', 'Repression', 'Mixed', 'Undefined']
    table = pd.crosstab(pairs['curated'], pairs['extri2']).reindex(index=labels, columns=labels, fill_value=0)
    kappa = cohens_kappa(table.values)
    return kappa.kappa, kappa.kappa_low, kappa.kappa_upp


def extri1_counts(space: Space, protein_coding_symbols: set[str]) -> dict:
    '''dbTF TRIs of ExTRI2 and of the high-confidence subset of ExTRI1, and the dbTF TRIs, dbTFs and protein-coding TGs that each has and the other lacks'''

    # Get the dbTF TRIs of each
    extri2 = space.db_tris['ExTRI2']
    extri1 = {tri for tri in zip(space.extri1_high_df[TF_COL], space.extri1_high_df[TG_COL]) if tri[0] in space.dbTFs}

    # Get their dbTFs and protein-coding TGs
    extri2_TFs, extri1_TFs = {tf for tf, _ in extri2}, {tf for tf, _ in extri1}
    extri2_TGs = {tg for _, tg in extri2} & protein_coding_symbols
    extri1_TGs = {tg for _, tg in extri1} & protein_coding_symbols

    return {
        'ExTRI2 dbTF TRIs': len(extri2),
        'ExTRI1 dbTF TRIs': len(extri1),
        'TRIs added': len(extri2 - extri1),
        'dbTFs added': len(extri2_TFs - extri1_TFs),
        'TGs added': len(extri2_TGs - extri1_TGs),
        'TRIs missing': len(extri1 - extri2),
        'dbTFs missing': len(extri1_TFs - extri2_TFs),
        'TGs missing': len(extri1_TGs - extri2_TGs),
    }


def overlap_significance(space: Space, combos: pd.DataFrame) -> pd.DataFrame:
    '''
    Among the dbTF TF-TG pairs that share a candidate sentence of the abstracts a resource cites, does ExTRI2 have those that the resource records
    for that abstract more often than the others? One-sided Fisher's exact test (hypergeometric), as log10 P, since P underflows.
    Pairs that ExTRI2 has only under another member of the TF's family are left out of the others, so that a TRI in ExTRI2 counts once
    '''
    # Get the pairs that share a candidate sentence of a cited abstract, in CollecTRI2's symbols, with the combinations in one sentence (which
    # may share it under another name) and ExTRI2's combinations, and the key of each dbTF one at the family level
    collectri2_symbol = {new: old for old, new in ALIAS.items()}
    cited = space.candidates[space.candidates['PMID'].isin(set(combos['PMID']))]
    in_sentence = {(p, collectri2_symbol.get(tf, tf), collectri2_symbol.get(tg, tg)) for p, tf, tg in zip(cited['PMID'], cited['tf'], cited['tg'])}
    one = combos[combos['one_sentence']]
    in_sentence |= set(zip(one['PMID'], one['tf'], one['tg'])) | set(space.extri2_mor)
    family = {(p, tf, tg): (p, COMPLEX_OF.get(tf, tf), tg) for p, tf, tg in in_sentence if tf in space.dbTFs}

    rows = {}
    for name, sources in RESOURCE_ROWS.items():
        # Split the pairs of the abstracts that the sources cite into those they record for that abstract and the others
        c = combos[combos['source'].isin(sources)]
        keys, cited_PMIDs = set(zip(c['PMID'], c['tf'], c['tg'])), set(c['PMID'])
        recorded_fam = {(p, COMPLEX_OF.get(tf, tf), tg) for p, tf, tg in keys}
        pairs = {key for key in family if key[0] in cited_PMIDs}
        recorded = pairs & keys

        others = {key for key in pairs if family[key] not in recorded_fam and (key in space.extri2_mor or family[key] not in space.extri2_fam)}

        # Number of each in ExTRI2, and P of at least that many recorded ones among all those in ExTRI2
        a = sum(family[key] in space.extri2_fam for key in recorded)
        b = sum(key in space.extri2_mor for key in others)
        log10_P = hypergeom.logsf(a - 1, len(recorded) + len(others), a + b, len(recorded)) / np.log(10)
        rows[name] = {'recorded': len(recorded), 'recorded: in ExTRI2 %': round(100 * a / len(recorded), 1), 'not recorded': len(others),
                      'not recorded: in ExTRI2 %': round(100 * b / len(others), 1), 'log10 P': round(log10_P)}
    return pd.DataFrame(rows).T


def resource_comparison_table(space: Space, combos: pd.DataFrame) -> pd.DataFrame:
    '''
    One row per source of CollecTRI2 (ExTRI2, NTNU curated, the ten resources) and the ten pooled, as text: TRIs of all TF types (in no other
    source), dbTF TRIs (% also in ExTRI2) and, for the curated ones, the comparison of their combinations with ExTRI2; "–" where it does not apply
    '''
    # Get which sources have each row of CollecTRI2, and the comparison of the combinations with ExTRI2
    sources = ['ExTRI2', NTNU] + CURATED_SOURCES
    presence = space.collectri2_df[[f'[{s}] present' for s in sources]].notna()
    presence.columns = sources
    recall, mor = combination_recall(combos), mor_agreement(space, combos)

    def extri2_share(tris: set) -> float:
        # % of the TRIs that ExTRI2 also has, at the family level
        return 100 * sum((COMPLEX_OF.get(tf, tf), tg) in space.extri2_fam_tris for tf, tg in tris) / len(tris)

    def recall_columns(name: str, digits: int) -> dict[str, str]:
        # Combinations (% in one sentence), % in ExTRI2 (95% CI), % in ExTRI2 of those in one sentence and, if the resource gives signs, % same MoR (opposite)
        n, found, one = recall.loc[name, 'combinations'], recall.loc[name, 'in ExTRI2'], recall.loc[name, 'one sentence']
        columns = {'TRI–PMID combinations (% same sentence)': f"{n:,} ({100 * one / n:.{digits}f})", 'In ExTRI2, % (95% CI)': format_ci(found, n, digits),
                   'In ExTRI2 of those in one sentence, % (95% CI)': format_ci(found, one, digits)}
        if mor.loc[name, 'compared'] > 0:
            columns['MoR, same (opposite)'] = f"{mor.loc[name, 'same %']:.{digits}f} ({mor.loc[name, 'opposite %']:.{digits}f})"
        return columns

    rows = {}
    for source in sources:
        # TRIs of all TF types, and those in no other source
        unique = (presence[source] & ~presence.drop(columns=source).any(axis=1)).sum()
        row = {'TRIs, all TF types (unique)': f"{presence[source].sum():,} ({unique:,})"}

        # dbTF TRIs, % also in ExTRI2, and the comparison of the combinations with ExTRI2
        tris = space.db_tris[source]
        if source == 'ExTRI2':
            row['dbTF TRIs (% also in ExTRI2)'] = f"{len(tris):,} (–)"
        else:
            row['dbTF TRIs (% also in ExTRI2)'] = f"{len(tris):,} ({extri2_share(tris):.0f})"
            row.update(recall_columns(DISPLAY_NAMES.get(source, source), 0))
        rows[DISPLAY_NAMES.get(source, source)] = row

    # The ten pooled: dbTF TRIs, and the comparison of their combinations
    ten = set().union(*(space.db_tris[s] for s in CURATED_SOURCES))
    rows[POOL] = {'dbTF TRIs (% also in ExTRI2)': f"{len(ten):,} ({extri2_share(ten):.1f})", **recall_columns(POOL, 1)}
    return pd.DataFrame(rows).T.fillna('–')

# ============================== 5. Figures ==============================

BLUE, LIGHT_BLUE, RED = '#2c7fb8', '#9ecae1', '#c0392b'
ORANGE_DEEP, ORANGE_MID, ORANGE_LIGHT = '#d94801', '#fd8d3c', '#fdd0a2'
GREY_MID, GREY_LABEL = '#c4c3bd', '#5f5e5a'
GOLD, GOLD_LIGHT = '#d4a017', '#f1d98a'
LINE_DARK, LINE_LIGHT = '#7a7a7a', '#c8c8c8'

# Rows of the figures from top to bottom: the ten resources with the fewest dbTF TRIs first, then NTNU curated, then the pooled row
SOURCE_ORDER = ['IntAct', 'GOA', 'CytReg', 'Pavlidis2021', 'HTRIdb', 'SIGNOR', 'DoRothEA_A', 'TFactS', 'TRRUST', 'GEREDB']
FIGURE_POOL = 'Pooled (excluding NTNU)'
NTNU_NAME = DISPLAY_NAMES[NTNU]
FIGURE_ROWS = SOURCE_ORDER + [NTNU_NAME, FIGURE_POOL]

# Shades of the bars of dbTFs, TGs and TRIs of each source: also in ExTRI2, in other sources only, unique. Purple, not orange, for the dbTFs:
# orange means 'lost' in the bars of where curated TRIs are lost
COUNT_SHADES = {'dbTFs': ['#6a51a3', '#9e9ac8', '#cbc9e2'], 'TGs': ['#d6338a', '#f47cb3', '#fcc5dc'], 'TRIs': [BLUE, '#6baed6', '#c6dbef']}
# Legend and colour of each step in the bars of where curated TRIs are lost
LOSS_LEGEND = {IN_EXTRI2: ('in ExTRI2', BLUE), REMOVED: ('classified TRI, then removed', ORANGE_DEEP), NOT_TRI: ('classified Not TRI', ORANGE_MID),
               ONE_ABSTRACT: ('TF and TG in one abstract, never in one sentence', ORANGE_LIGHT), NO_ABSTRACT: ('TF and TG never in one abstract', GREY_MID)}
# Legend and colour of each group of _extri2_groups
EXTRI2_SIDE_LEGEND = {'recorded': ('recorded by the resource for the same PMID', BLUE), 'elsewhere': ('otherwise recorded by one of the ten (regardless of PMID)', LIGHT_BLUE),
                      'by none': ('not recorded by any of the ten', GREY_MID)}
# Legend and colour of each category of MOR_COMPARISON
MOR_LEGEND = {'same': ('same MoR', BLUE), 'Undefined in ExTRI2': ('Undefined in ExTRI2', GREY_MID), 'partial: ExTRI2 Mixed': ('ExTRI2: both; resource: one', GOLD_LIGHT),
              'partial: curated Mixed': ('resource: both; ExTRI2: one', GOLD), 'opposite': ('opposite MoR', RED)}


def _style(ax) -> None:
    '''Style of the bar charts: no spines but the bottom one, vertical grid lines, no y ticks, and the pooled row's name in bold'''
    ax.spines[['top', 'right', 'left']].set_visible(False)
    ax.grid(axis='x', color='#e6e5e0', lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(axis='y', length=0)
    for label in ax.get_yticklabels():
        if label.get_text() == FIGURE_POOL:
            label.set_weight('bold')


def _label_inside(ax, end: float, y: float, text: str, size: float) -> None:
    '''White bold label right-aligned at the end of a bar segment that starts at 0, made smaller (down to size 9) until it fits in the segment'''
    renderer = ax.figure.canvas.get_renderer()
    to_data = ax.transData.inverted()
    while True:
        t = ax.text(end - 1.0, y, text, va='center', ha='right', color='white', fontsize=size, weight='bold')
        # Stop once its left edge is inside the segment
        x0 = to_data.transform(t.get_window_extent(renderer).get_points())[0, 0]
        if x0 >= 0.5 or size <= 9:
            return
        t.remove()
        size -= 0.5


def _source_counts(space: Space) -> tuple[dict[str, pd.DataFrame], pd.Index]:
    '''
    dbTFs, TGs and dbTF TRIs of each source of CollecTRI2 and of ExTRI1 (high confidence), each split into those also in ExTRI2, those in other
    sources only, and the unique ones. Rows are matched exactly here. Returns ({'dbTFs': table, 'TGs': table, 'TRIs': table}, the sources from
    most to fewest dbTF TRIs)
    '''
    # Add ExTRI1's TRIs to the rows of CollecTRI2, and keep those of dbTFs
    e1 = space.extri1_high_df[[TF_COL, TG_COL]].drop_duplicates().assign(**{'[ExTRI] present': True})
    df = space.collectri2_df.merge(e1, on=[TF_COL, TG_COL], how='outer')
    df = df[df[TF_COL].isin(space.dbTFs)]

    # Get which sources have each TRI, under the names of the figures
    present_cols = [c for c in df.columns if 'present' in c]
    presence = df[present_cols].notna()
    presence.columns = [re.sub(r'[\[\]]', '', c.replace(' present', '').strip()) for c in present_cols]
    presence = presence.rename(columns={'ExTRI': 'ExTRI1', **DISPLAY_NAMES})

    def split(presence: pd.DataFrame) -> pd.DataFrame:
        # For each source, its items: in total, also in ExTRI2 (for ExTRI2 itself: in any other source), in other sources only, and unique
        rows = {}
        for source in presence.columns:
            in_others_m = presence.drop(columns=[source]).any(axis=1)
            total = presence[source].sum()
            unique = (presence[source] & ~in_others_m).sum()
            in_extri2 = (presence[source] & (in_others_m if source == 'ExTRI2' else presence['ExTRI2'])).sum()
            rows[source] = dict(total=total, in_extri2=in_extri2, other=total - in_extri2 - unique, unique=unique)
        return pd.DataFrame(rows).T

    # Split the TRIs, and the dbTFs and TGs (a source has a gene if it has any TRI of it), with the sources sorted by their dbTF TRIs
    tris = split(presence)
    order = tris['total'].sort_values(ascending=False).index
    counts = {'dbTFs': split(presence.groupby(df[TF_COL]).any()).loc[order],
              'TGs': split(presence.groupby(df[TG_COL]).any()).loc[order],
              'TRIs': tris.loc[order]}
    return counts, order


def _draw_source_counts(fig, rect_left: tuple, rect_right: tuple, counts: dict[str, pd.DataFrame], order: pd.Index) -> tuple:
    '''
    Three bars per source (dbTFs, TGs, dbTF TRIs), each split by overlap with ExTRI2, from the bottom in the order of order, on a broken x-axis at
    the same scale on both sides: 0-30,000 on the left axes, 100,000-118,000 on the right ones.
    Returns (left axes, y of the centre of each source, y of the line below each source)
    '''
    segments = [('in_extri2', 'also in ExTRI2'), ('other', 'in other sources only'), ('unique', 'unique')]
    ax_l, ax_r = fig.add_axes(rect_left), fig.add_axes(rect_right)

    def percent(part: float, total: float) -> str:
        # Percentage without decimals, or "<1" for a small non-zero one
        return '<1' if 0 < 100 * part / total < 0.5 else f"{100 * part / total:.0f}"

    # Height of each bar and of each source, from the bottom
    bar_height, n, k = 0.27, len(order), len(counts)
    y_row = np.arange(n) * (k * bar_height + 0.15)
    centres = y_row + (k - 1) * bar_height / 2
    lines = y_row - bar_height / 2 - 0.075

    # Bars on both axes; the left one writes the total of the bars that end in it (and its % unique for ExTRI2)
    for ax, x_limits in [(ax_l, (0, 30000)), (ax_r, (100000, 118000))]:
        for i, (name, table) in enumerate(counts.items()):
            y = y_row + (k - 1 - i) * bar_height
            left = np.zeros(n)
            for (col, _), colour in zip(segments, COUNT_SHADES[name]):
                ax.barh(y, table[col].values, left=left, height=bar_height, color=colour)
                left += table[col].values
            for yi, (source, r) in zip(y, table.iterrows()):
                if ax is ax_l and r['total'] + 250 < x_limits[1]:
                    unique = f" ({percent(r['unique'], r['total'])}% unique)" if source == 'ExTRI2' else ''
                    ax.text(r['total'] + 300, yi, f"{int(r['total']):,}{unique}", va='center', ha='left', color='#555555', fontsize=13)
        ax.set_xlim(*x_limits)
        ax.spines['top'].set_visible(False)
        ax.xaxis.set_major_formatter(matplotlib.ticker.StrMethodFormatter('{x:,.0f}'))

    # One y-axis for both, with the names of the sources on the left
    ax_l.set_yticks(centres, order)
    ax_r.set_yticks([])
    ax_r.patch.set_visible(False)
    ax_l.spines['right'].set_visible(False)
    ax_r.spines[['left', 'right']].set_visible(False)
    y_top = y_row[-1] + (k - 0.5) * bar_height + 0.075
    ax_l.set_ylim(lines[0], y_top + 0.1)
    ax_r.set_ylim(lines[0], y_top + 0.1)

    # Total of ExTRI2's TRIs, at the end of its bar on the right axes
    extri2 = counts['TRIs'].loc['ExTRI2']
    ax_r.text(extri2['total'] + 300, y_row[list(order).index('ExTRI2')], f"{int(extri2['total']):,} ({percent(extri2['unique'], extri2['total'])}% unique)",
              va='center', ha='left', color='#555555', fontsize=13, clip_on=False)

    # Break: diagonal marks on the x-axis, and the ticks of each side
    width_ratio = rect_left[2] / rect_right[2]
    for ax, x, d in [(ax_l, 1, 0.012), (ax_r, 0, 0.012 * width_ratio)]:
        ax.plot([x - d, x + d], [-0.012, 0.012], transform=ax.transAxes, color='black', lw=1, clip_on=False)
    ax_l.set_xticks(range(0, 30000, 10000))
    ax_r.set_xticks([110000])
    ax_l.set_xlabel('Number of dbTFs, TGs or dbTF TRIs')
    ax_l.xaxis.set_label_coords(0.82, -0.045)

    # Legend in the top right corner, right-aligned with the end of the x-axis: a column of three square swatches per bar type
    pos_l, pos_r = ax_l.get_position(), ax_r.get_position()
    w, h = 0.27, 0.19 * pos_l.height
    legend = fig.add_axes([pos_r.x1 - w, pos_l.y1 - h, w, h])
    legend.set_xlim(0, 1)
    legend.set_ylim(0, 1)
    legend.axis('off')
    legend.add_patch(plt.Rectangle((0, 0), 1.03, 1, color='white', zorder=0, clip_on=False))
    swatch = 0.17 * (fig.get_figheight() * h) / (fig.get_figwidth() * w)   # Width in axes units that makes it square
    for x, name in zip([0.065, 0.215, 0.36], counts):
        legend.text(x, 0.85, name, ha='center', va='bottom', fontsize=13, color=COUNT_SHADES[name][0], weight='bold')
        for y, colour in zip([0.6, 0.35, 0.1], COUNT_SHADES[name]):
            legend.add_patch(plt.Rectangle((x - swatch / 2, y), swatch, 0.17, color=colour))
    for y, (_, label) in zip([0.6, 0.35, 0.1], segments):
        legend.text(0.44, y + 0.085, label, ha='left', va='center', fontsize=14)

    # Lines between sources across both axes; a darker one above the sources related to ExTRI2 (NTNU curated dataset, ExTRI1)
    trans = matplotlib.transforms.blended_transform_factory(fig.transFigure, ax_l.transData)
    above_related = list(order).index(NTNU_NAME) + 1
    for j in range(1, n):
        colour, lw = (LINE_DARK, 1.0) if j == above_related else (LINE_LIGHT, 0.6)
        ax_l.plot([pos_l.x0, pos_r.x1], [lines[j]] * 2, transform=trans, color=colour, lw=lw, zorder=0, clip_on=False)
    return ax_l, centres, lines


def _draw_where_lost(fig, left: float, width: float, ax_counts, centres: np.ndarray, lines: np.ndarray, order: pd.Index,
                     tris: pd.DataFrame, combinations: pd.DataFrame) -> None:
    '''
    Two bars per resource, at the height of its source in the source counts (ax_counts): % of its dbTF TRIs (upper) and of its combinations
    (lower) at each step. The pooled row goes at the height of ExTRI1, and the x-axis at the line below it
    '''
    # Height of each resource
    names = list(order)
    y_centre = {name: centres[i] for i, name in enumerate(names) if name not in ('ExTRI1', 'ExTRI2')}
    y_centre[FIGURE_POOL] = centres[names.index('ExTRI1')]

    # Axes from the line below ExTRI1 to the top of the source counts (heights converted from the source counts to the figure)
    extri1_row = names.index('ExTRI1')
    y0, y1 = lines[extri1_row], ax_counts.get_ylim()[1]
    fig_y0, fig_y1 = (fig.transFigure.inverted().transform(ax_counts.transData.transform((0, y)))[1] for y in (y0, y1))
    ax = fig.add_axes([left, fig_y0, width, fig_y1 - fig_y0])
    ax.set_ylim(y0, y1)
    ax.set_xlim(0, 100)

    # Bars, with the % in ExTRI2 of all and (in brackets) of those whose TF and TG are in one abstract, and n at the end
    gap = 0.03
    for name, y in y_centre.items():
        height = 0.34 if name == FIGURE_POOL else 0.30
        for table, offset in [(tris, height / 2 + gap / 2), (combinations, -(height / 2 + gap / 2))]:
            r = table.loc[name]
            share, start = 100 * r / r.sum(), 0
            for step, (label, colour) in LOSS_LEGEND.items():
                ax.barh(y + offset, share[step], left=start, height=height, color=colour, edgecolor='white', lw=0.8,
                        label=label if (name == FIGURE_POOL and offset > 0) else None)
                start += share[step]
            in_abstract = 100 * r[IN_EXTRI2] / r.drop(NO_ABSTRACT).sum()
            _label_inside(ax, share[IN_EXTRI2], y + offset, f"{share[IN_EXTRI2]:.0f}% ({in_abstract:.0f}%)", 14)
            ax.text(101, y + offset, f"{int(r.sum()):,}", va='center', ha='left', color=GREY_LABEL, fontsize=14)
    ax.text(101, y1, 'n', va='top', ha='left', color=GREY_LABEL, fontsize=14)

    # Lines between resources, as in the source counts; darker above NTNU curated and above the pooled row
    above_ntnu = names.index(NTNU_NAME) + 1
    for j in range(extri1_row + 1, len(names)):
        colour, lw = (LINE_DARK, 1.0) if j in (above_ntnu, extri1_row + 1) else (LINE_LIGHT, 0.6)
        ax.axhline(lines[j], color=colour, lw=lw, zorder=0)

    # Names
    ax.set_yticks(list(y_centre.values()), list(y_centre))
    _style(ax)

    ax.set_xlabel("% of curated dbTF TRIs (upper)\nor TRI–PMID combinations (lower)")
    ax.legend(ncol=1, frameon=False, loc='upper left', bbox_to_anchor=(-0.5, -0.103), fontsize=15, handlelength=1.3)


def _draw_stacked(ax, counts: pd.DataFrame, legend: dict[str, tuple[str, str]], xlabel: str, cumulative: bool = False) -> None:
    '''
    One stacked bar per row of counts, from the top, in % of the row's total, with its segments in the order of legend (column -> (label, colour)).
    On each bar: the % of the first segment, n at its end and, if cumulative, the % of the first two segments together
    '''
    shares = (counts.div(counts.sum(axis=1), axis=0) * 100).fillna(0)
    n = counts.sum(axis=1)
    y = np.arange(len(shares))[::-1]

    # Segments
    left = np.zeros(len(shares))
    for column, (label, colour) in legend.items():
        ax.barh(y, shares[column].values, left=left, height=0.8, color=colour, edgecolor='white', lw=1, label=label)
        left += shares[column].values

    # Values on each bar; a row with nothing to compare says so
    first, second = list(legend)[:2]
    for yi, name in zip(y, shares.index):
        if n.get(name, 0):
            _label_inside(ax, shares.loc[name, first], yi, f"{shares.loc[name, first]:.0f}%", 15)
            ax.text(101, yi, f"{int(n[name]):,}", va='center', ha='left', color=GREY_LABEL, fontsize=15)
            if cumulative:
                end = shares.loc[name, first] + shares.loc[name, second]
                ax.text(end - 1.0, yi, f"{end:.0f}%", va='center', ha='right', color='#0b0b0b', fontsize=15, weight='bold')
        else:
            ax.text(1, yi, 'no sign per PMID', va='center', ha='left', color=GREY_LABEL, fontsize=15, style='italic')
    ax.text(101, y.max() + 0.55, 'n', ha='left', va='bottom', color=GREY_LABEL, fontsize=15)

    # Axes and names, with darker lines above NTNU curated and above the pooled row
    ax.set_ylim(y.min() - 0.55, y.max() + 0.55)
    ax.set_yticks(y, shares.index)
    ax.set_xlim(0, 100)
    for name in (NTNU_NAME, FIGURE_POOL):
        ax.axhline(y[list(shares.index).index(name)] + 0.5, color=LINE_DARK, lw=1.0)
    ax.set_xlabel(xlabel)
    _style(ax)
    ax.legend(ncol=1, frameon=False, loc='lower left', bbox_to_anchor=(-0.02, 1.0), fontsize=15, handlelength=1.3)


def plot_curated_comparison(space: Space, combos: pd.DataFrame, steps: dict[tuple, str], path: str) -> plt.Figure:
    '''
    Four panels, saved to path:
    A: dbTFs, TGs and dbTF TRIs of each source, split by overlap with ExTRI2
    B: how far each resource's dbTF TRIs (in any abstract) and combinations (in the abstract of their PMID) get in ExTRI2's pipeline
    C: ExTRI2's combinations within the PMIDs that each resource cites, by how the resources record them
    D: agreement on the MoR
    '''
    # A: the sources in the order of the data, which must be that of SOURCE_ORDER, used by the other figures
    counts, order = _source_counts(space)
    data_order = [s for s in reversed(order) if s not in ('ExTRI1', 'ExTRI2', NTNU_NAME)]
    if data_order != SOURCE_ORDER:
        raise ValueError(f"The resources' order by dbTF TRIs has changed: set SOURCE_ORDER to {data_order}")

    # B, C, D: one row per resource. dbTF TRIs and combinations at each step, ExTRI2's combinations in each group, and MoR comparisons in each category
    tris = tris_by_furthest_step(space, steps).drop(columns='dbTF TRIs').rename(index={POOL: FIGURE_POOL})
    combinations, extri2_groups, mor = {}, {}, {}
    for name, sources in RESOURCE_ROWS.items():
        name = FIGURE_POOL if name == POOL else name
        combinations[name] = _unique_combinations(combos, sources)['step'].value_counts().reindex(TRI_STEPS, fill_value=0)
        extri2_groups[name] = pd.Series(_extri2_groups(space, sources)).value_counts().reindex(EXTRI2_GROUPS, fill_value=0)
        mor[name] = _mor_pairs(space, combos, sources)['category'].value_counts().reindex(MOR_COMPARISON, fill_value=0)

    with plt.rc_context({'font.family': 'DejaVu Sans', 'font.size': 15}):
        fig = plt.figure(figsize=(14, 17.2))

        # Upper block: A and B, with the rows lined up
        bottom, height = 0.465, 0.52
        ax_a, centres, lines = _draw_source_counts(fig, (0.09, bottom, 0.215, height), (0.315, bottom, 0.11, height), counts, order)
        _draw_where_lost(fig, 0.635, 0.32, ax_a, centres, lines, order, tris, pd.DataFrame(combinations).T)

        # Lower block: C and D, side by side
        ax_c = fig.add_axes([0.195, 0.03, 0.235, 0.21])
        _draw_stacked(ax_c, pd.DataFrame(extri2_groups).T.loc[FIGURE_ROWS], EXTRI2_SIDE_LEGEND, "% of ExTRI2's TRI–PMID combinations", cumulative=True)
        ax_d = fig.add_axes([0.735, 0.03, 0.235, 0.21])
        _draw_stacked(ax_d, pd.DataFrame(mor).T.loc[FIGURE_ROWS], MOR_LEGEND, '% of signed TRI–PMID combinations')

        for letter, x, y in [('A', 0.0, 0.995), ('B', 0.45, 0.995), ('C', 0.0, 0.355), ('D', 0.51, 0.355)]:
            fig.text(x, y, letter, fontsize=22, weight='bold', va='top')
        fig.savefig(path, bbox_inches='tight')
    return fig


def plot_by_paper_size(combos: pd.DataFrame, path: str) -> plt.Figure:
    '''
    Bubbles per resource (rows) and number of dbTF TRIs that the resource takes from the paper (columns), saved to path.
    Area: share of the resource's combinations. Colour and number: % of them in ExTRI2
    '''
    # Share of the combinations, % in ExTRI2 and number in each bin, keeping the empty bins
    tables = {}
    for name, sources in RESOURCE_ROWS.items():
        u = _unique_combinations(combos, sources)
        g = u.groupby(pd.cut(u['TRIs_from_paper'], PAPER_SIZE_BINS, labels=PAPER_SIZE_LABELS), observed=False)['in_extri2'].agg(['size', 'mean'])
        tables[FIGURE_POOL if name == POOL else name] = pd.DataFrame({'share': g['size'] / len(u), 'recall': 100 * g['mean'], 'n': g['size']})

    with plt.rc_context({'font.family': 'DejaVu Sans', 'font.size': 10}):
        fig, ax = plt.subplots(figsize=(9.0, 6.2))

        # Bubbles of area 1400 × share + 8 (points squared), with the % in ExTRI2 next to those of at least 20 combinations, and n at the end of each row
        y = np.arange(len(FIGURE_ROWS))[::-1]
        for yi, row in zip(y, FIGURE_ROWS):
            t = tables[row]
            for xi, b in enumerate(PAPER_SIZE_LABELS):
                if t.loc[b, 'n'] == 0:
                    continue
                points = ax.scatter(xi, yi, s=1400 * t.loc[b, 'share'] + 8, c=[t.loc[b, 'recall']], cmap='Blues', vmin=0, vmax=100, edgecolor=GREY_LABEL, lw=0.6)
                if t.loc[b, 'n'] >= 20:
                    ax.text(xi + 0.24, yi, f"{t.loc[b, 'recall']:.0f}", va='center', fontsize=8.5)
            ax.text(len(PAPER_SIZE_LABELS) - 0.35, yi, f"{int(t['n'].sum()):,}", va='center', color=GREY_LABEL, fontsize=8.5)
        ax.text(len(PAPER_SIZE_LABELS) - 0.35, y.max() + 0.8, 'n', color=GREY_LABEL, fontsize=8.5)

        # Axes and names, with darker lines above NTNU curated and above the pooled row
        ax.set_xticks(range(len(PAPER_SIZE_LABELS)), PAPER_SIZE_LABELS)
        ax.set_xlim(-0.5, len(PAPER_SIZE_LABELS) - 0.1)
        ax.set_ylim(-0.7, len(FIGURE_ROWS) - 0.3)
        ax.set_yticks(y, FIGURE_ROWS)
        for name in (NTNU_NAME, FIGURE_POOL):
            ax.axhline(y[FIGURE_ROWS.index(name)] + 0.5, color=LINE_DARK, lw=1.0)
        ax.set_xlabel('dbTF TRIs that the resource takes from the paper')
        _style(ax)

        # Colour bar (every bubble shares its scale), and a legend of bubble sizes
        colorbar = fig.colorbar(points, ax=ax, fraction=0.03, pad=0.02)
        colorbar.set_label('% found by ExTRI2 for the cited PMID (number next to each bubble)')
        handles = [Line2D([], [], ls='', marker='o', markersize=np.sqrt(1400 * f + 8), markerfacecolor='white', markeredgecolor=GREY_LABEL, label=f'{100 * f:.0f}%')
                   for f in (0.05, 0.25, 0.5)]
        ax.legend(handles=handles, ncol=3, frameon=False, loc='lower left', bbox_to_anchor=(-0.02, 1.0), fontsize=8.5, columnspacing=2.5, borderaxespad=0.6)
        fig.tight_layout()
        fig.savefig(path, bbox_inches='tight')
    return fig


def plot_source_overlap(space: Space, path: str) -> plt.Figure:
    '''Heat map of the % of the dbTF TRIs of each source (rows) that are also in each other source (columns), saved to path'''
    order = ['ExTRI2'] + SOURCE_ORDER + [NTNU_NAME]
    overlap = source_overlap(space).loc[order, order]
    with plt.rc_context({'font.family': 'DejaVu Sans', 'font.size': 10}):
        fig, ax = plt.subplots(figsize=(9.0, 6.2))

        # Colours without the diagonal, which is drawn grey; the % in each other cell
        values = overlap.values.copy()
        np.fill_diagonal(values, np.nan)
        image = ax.imshow(values, cmap='Blues', vmin=0, vmax=100)
        for i in range(len(order)):
            for j in range(len(order)):
                if i == j:
                    ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, color='#f0efeb'))
                else:
                    ax.text(j, i, f"{overlap.values[i, j]:.0f}", ha='center', va='center', fontsize=8, color='white' if overlap.values[i, j] > 55 else '#0b0b0b')

        # Names, with ExTRI2 set apart by white lines
        ax.set_xticks(range(len(order)), order, rotation=45, ha='right', fontsize=9)
        ax.set_yticks(range(len(order)), order, fontsize=9)
        ax.axvline(0.5, color='white', lw=3)
        ax.axhline(0.5, color='white', lw=3)
        ax.set_xlabel('… are also in this source')
        ax.set_ylabel('% of the dbTF TRIs of this source …')
        fig.colorbar(image, ax=ax, fraction=0.035, label='%')
        ax.spines[:].set_visible(False)
        fig.tight_layout()
        fig.savefig(path, bbox_inches='tight')
    return fig
