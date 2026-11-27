"""Small, explicit API adapters. No inferred associations or simulated results."""
from datetime import datetime, timezone
import json
import re
from urllib.parse import quote
import requests

OT = 'https://api.platform.opentargets.org/api/v4/graphql'
GWAS = 'https://www.ebi.ac.uk/gwas/rest/api/v2'
PMC = 'https://www.ebi.ac.uk/europepmc/webservices/rest/search'


def stamp():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')


def http_json(url, params=None, payload=None):
    kwargs = dict(timeout=(8, 35), headers={'Accept': 'application/json', 'User-Agent': 'PrecisionBiologyExplorer/0.1 research prototype'})
    if payload is None:
        res = requests.get(url, params=params, **kwargs)
    else:
        res = requests.post(url, json=payload, **kwargs)
    res.raise_for_status()
    return res.json()


def graphql(query, variables=None):
    raw = http_json(OT, payload={'query': query, 'variables': variables or {}})
    if raw.get('errors'):
        raise RuntimeError('; '.join(e.get('message', 'GraphQL error') for e in raw['errors']))
    if 'data' not in raw or raw['data'] is None:
        raise RuntimeError('Open Targets returned no data field.')
    return raw['data']


def pack(source, query, raw, **extra):
    return {'source': source, 'query': query, 'retrieved_utc': stamp(), 'response': raw, **extra}


def search_entities(term, mode):
    q = '''query Search($q: String!) { search(queryString: $q, entityNames: ["%s"], page: {index: 0, size: 12}) { hits { id name entity description } } }''' % mode
    data = graphql(q, {'q': term})
    return pack('Open Targets', {'query': q, 'variables': {'q': term}}, data)


def root(mode):
    return ('target', 'ensemblId') if mode == 'target' else ('disease', 'efoId')


def association_data(entity_id, mode, limit, indirect=False):
    field, arg = root(mode)
    rel = 'associatedDiseases' if mode == 'target' else 'associatedTargets'
    other = 'disease { id name }' if mode == 'target' else 'target { id approvedSymbol approvedName }'
    # Query source-level scores separately from the aggregate; preserve source identifiers.
    q = '''query Assoc($id: String!) { %s(%s: $id) { id %s(page: {index: 0, size: %d}, enableIndirect: %s) { count rows { score %s datasourceScores { id score } } } } }''' % (field, arg, rel, limit, str(indirect).lower(), other)
    data = graphql(q, {'id': entity_id})
    node = data.get(field)
    if node is None:
        raise RuntimeError('Selected entity was not returned by Open Targets.')
    return pack('Open Targets', {'query': q, 'variables': {'id': entity_id}}, node.get(rel), indirect=indirect)


def clinical_data(entity_id, mode):
    field, arg = root(mode)
    q = '''query Clinical($id: String!) { %s(%s: $id) { id drugAndClinicalCandidates { count rows { id maxClinicalStage drug { id name } } } } }''' % (field, arg)
    try:
        data = graphql(q, {'id': entity_id})
        if data.get(field) is None:
            raise RuntimeError('Selected entity was not returned by Open Targets.')
        return pack('Open Targets', {'query': q, 'variables': {'id': entity_id}}, data[field].get('drugAndClinicalCandidates'), schema='drugAndClinicalCandidates')
    except RuntimeError as exc:
        # Older releases expose knownDrugs. Do not convert an unavailable endpoint into a zero.
        if 'Cannot query field' not in str(exc) and 'Unknown field' not in str(exc):
            raise
        q = '''query Clinical($id: String!) { %s(%s: $id) { id knownDrugs(size: 50) { count rows { phase drug { id name } } } } }''' % (field, arg)
        data = graphql(q, {'id': entity_id})
        if data.get(field) is None:
            raise RuntimeError('Selected entity was not returned by Open Targets.')
        return pack('Open Targets', {'query': q, 'variables': {'id': entity_id}}, data[field].get('knownDrugs'), schema='knownDrugs')


def tractability_data(entity_id):
    q = '''query Tractability($id: String!) { target(ensemblId: $id) { id tractability { label modality value } } }'''
    data = graphql(q, {'id': entity_id})
    if data.get('target') is None:
        raise RuntimeError('Selected gene was not returned by Open Targets.')
    return pack('Open Targets', {'query': q, 'variables': {'id': entity_id}}, data['target'].get('tractability'))


def gwas_studies(term, mode, ontology_id='', page=0):
    if mode == 'target':
        filters = {'mapped_gene': term, 'extended_geneset': 'false'}
    else:
        filters = {'efo_trait': ontology_id or term, 'show_child_traits': 'false'}
    params = {**filters, 'page': page, 'size': 20}
    data = http_json(GWAS + '/studies', params=params)
    return pack('GWAS Catalog v2', {'url': GWAS + '/studies', 'parameters': params}, data)


def gwas_ancestries(accession, page=0):
    if not re.fullmatch(r'GCST\d+', accession):
        raise ValueError('A valid GCST study accession is required.')
    url = GWAS + '/studies/' + accession + '/ancestries'
    params = {'page': page, 'size': 20}
    return pack('GWAS Catalog v2', {'url': url, 'parameters': params}, http_json(url, params=params))


def collection(raw, expected):
    """Support documented list responses and common collection envelopes. Fail on unknown shape."""
    if isinstance(raw, list):
        return raw
    if isinstance(raw, dict):
        for key in (expected, 'results', 'content', 'data', 'items', 'records'):
            val = raw.get(key)
            if isinstance(val, list):
                return val
            if isinstance(val, dict):
                for sub in (expected, 'results', 'content', 'items', 'records'):
                    if isinstance(val.get(sub), list):
                        return val[sub]
        if isinstance(raw.get('_embedded'), dict) and isinstance(raw['_embedded'].get(expected), list):
            return raw['_embedded'][expected]
    raise ValueError('Unrecognised response structure. Inspect the raw JSON; do not interpret this as no evidence.')


def study_accession(record):
    for k in ('accession_id', 'accessionId', 'study_accession', 'studyAccession', 'accession', 'id'):
        val = record.get(k)
        if isinstance(val, str) and re.fullmatch(r'GCST\d+', val):
            return val
    return ''


def display_rows(records):
    return [{k: json.dumps(v, ensure_ascii=False) if isinstance(v, (dict, list)) else v for k,v in row.items()} for row in records if isinstance(row, dict)]


def literature(query, sort, limit):
    params = {'query': query, 'format': 'json', 'resultType': 'lite', 'pageSize': limit}
    if sort == 'Newest':
        params['sort'] = 'P_PDATE_D desc'
    elif sort == 'Most cited':
        params['sort'] = 'CITED desc'
    raw = http_json(PMC, params=params)
    if 'resultList' not in raw or 'hitCount' not in raw:
        raise RuntimeError('Europe PMC returned an unexpected response.')
    return pack('Europe PMC', {'url': PMC, 'parameters': params}, raw)


def article_rows(raw):
    out = []
    for rec in raw.get('resultList', {}).get('result', []):
        src, ident = rec.get('source',''), rec.get('id','')
        out.append({'Year': rec.get('pubYear'), 'Title': rec.get('title'), 'Authors': rec.get('authorString'), 'Journal': rec.get('journalTitle'), 'PMID': rec.get('pmid') or (ident if src == 'MED' else None), 'DOI': rec.get('doi'), 'Citations': rec.get('citedByCount'), 'Source': src, 'Article': f'https://europepmc.org/article/{quote(str(src),safe="")}/{quote(str(ident),safe="")}' if src and ident else None})
    return out
