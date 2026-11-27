import json
import re
import pandas as pd
import streamlit as st
import plotly.express as px
import evidence as ev
import immune_expression as ie

st.set_page_config(page_title='Precision Biology Explorer', page_icon='🧬', layout='wide')
st.title('Precision Biology Explorer')
st.caption('v0.2 • Research prototype • Source-linked molecular and clinical evidence')
st.info('Use public, non-confidential search terms only. Queries are sent to external databases. This tool is for exploratory research, not clinical decisions.')

# Cache each independent request; failures remain visible, never replaced with invented data.
@st.cache_data(ttl=3600, show_spinner=False)
def cached(method, *args):
    return getattr(ev, method)(*args)


def fetch(method, *args):
    try:
        with st.spinner('Retrieving source data…'):
            return cached(method, *args)
    except Exception as e:
        st.error(f'Source unavailable or request failed: {e}')
        st.caption('A failed request is not evidence that an association or study is absent.')
        return None


def raw_download(bundle, name):
    st.caption(f"Source: {bundle['source']} | Retrieved (UTC): {bundle['retrieved_utc']}")
    st.download_button('Download source response + query (JSON)', json.dumps(bundle, indent=2, ensure_ascii=False), name + '.json', 'application/json', key='json_'+name)
    with st.expander('Inspect source query and raw response'):
        st.json(bundle, expanded=False)


def table(records, name, bundle=None, link_cols=()):
    if not records:
        st.info('No records were returned in this response.')
        return pd.DataFrame()
    frame = pd.DataFrame(records)
    config = {c: st.column_config.LinkColumn(c, display_text='Open record') for c in link_cols if c in frame}
    st.dataframe(frame, use_container_width=True, hide_index=True, column_config=config)
    export = frame.copy()
    if bundle:
        export['Source database'] = bundle['source']
        export['Retrieved UTC'] = bundle['retrieved_utc']
        export['Query'] = json.dumps(bundle['query'], ensure_ascii=False)
    st.download_button('Download table (CSV)', export.to_csv(index=False).encode('utf-8'), name+'.csv', 'text/csv', key='csv_'+name)
    return frame

with st.sidebar:
    workspace = st.radio('Workspace', ['Evidence explorer', 'Immune-cell expression'], key='workspace')
if workspace == 'Immune-cell expression':
    ie.render()
    st.stop()

with st.sidebar:
    st.header('Explore')
    with st.form('search'):
        mode_label = st.radio('Start with', ['Gene', 'Disease'])
        term = st.text_input('Gene symbol or disease name', placeholder='MAP4K1 or uterine fibroids')
        go = st.form_submit_button('Search', type='primary')
    if go and term.strip():
        st.session_state['research_query'] = (term.strip(), 'target' if mode_label == 'Gene' else 'disease')
    elif go:
        st.warning('Enter a search term.')
    st.markdown('**Sources**')
    st.markdown('[Open Targets](https://platform.opentargets.org/)  \n[GWAS Catalog](https://www.ebi.ac.uk/gwas/)  \n[Europe PMC](https://europepmc.org/)')
    st.caption('Only bounded requests are made; the app does not attempt whole-database downloads.')

if 'research_query' not in st.session_state:
    st.subheader('Choose a gene or disease to get started')
    st.write('Suggested test cases: MAP4K1 (HPK1) and uterine fibroids (uterine leiomyoma).')
    st.write('Four evidence panels: Disease associations, Population genetics, Therapeutic targets and Supporting literature.')
    st.write('Choose Immune-cell expression in the sidebar to compare a gene panel across immune cell types.')
    st.stop()

term, mode = st.session_state['research_query']
st.header(term)
st.caption('Gene-first exploration' if mode == 'target' else 'Disease-first exploration')
panel = st.radio('Evidence panel', ['Disease associations', 'Population genetics', 'Therapeutic targets', 'Supporting literature'], horizontal=True, label_visibility='collapsed')
entity = None
# Population and literature queries are independent of Open Targets availability.
if panel in ('Disease associations', 'Therapeutic targets', 'Population genetics'):
    found = fetch('search_entities', term, mode)
    if found:
        hits = (found['response'].get('search') or {}).get('hits') or []
        if hits:
            names = {f"{h.get('name') or h['id']} | {h['id']}":h for h in hits if h.get('id')}
            if names:
                exact = next((i for i,k in enumerate(names) if (names[k].get('name') or '').casefold() == term.casefold()), None)
                chosen = st.selectbox('Confirm the matching Open Targets entity', list(names), index=exact, key=f'entity_{mode}_{term}', placeholder='Select the correct gene or disease')
                entity = names.get(chosen)
                if entity:
                    st.caption(entity.get('description') or entity['id'])
        else:
            st.warning('Open Targets returned no matching entities. Try an official gene symbol or a disease synonym.')

if panel == 'Disease associations':
    st.subheader('Disease associations')
    st.caption('Open Targets aggregated evidence scores are rankings, not probabilities, effect sizes or proof of causality.')
    if not entity:
        st.info('Select an entity to view associations.')
    else:
        n = st.select_slider('Maximum associations returned', [10, 20, 50], value=20)
        indirect = st.checkbox('Include indirect evidence propagated through the disease ontology', value=False)
        b = fetch('association_data', entity['id'], mode, n, indirect)
        if b:
            data = b['response']
            if data is None:
                st.warning('Association field unavailable.')
            else:
                rows = []
                detail = []
                for r in data.get('rows') or []:
                    other = r.get('disease' if mode=='target' else 'target') or {}
                    oid = other.get('id')
                    label = other.get('name') if mode=='target' else other.get('approvedSymbol')
                    rows.append({'Association': label, 'ID': oid, 'Evidence score': r.get('score'), 'Record': f'https://platform.opentargets.org/{"disease" if mode=="target" else "target"}/{oid}' if oid else None})
                    for score in r.get('datasourceScores') or []:
                        detail.append({'Association': label, 'ID': oid, 'Evidence source': score.get('id'), 'Source score': score.get('score')})
                st.metric('Associations reported by source', data.get('count', 'Unknown'))
                st.caption(f'Displaying {len(rows)} returned records. Indirect evidence: {indirect}.')
                chart = pd.DataFrame(rows)
                if not chart.empty:
                    chart = chart.dropna(subset=['Evidence score']).sort_values('Evidence score', ascending=False).head(15)
                    if not chart.empty:
                        fig = px.bar(chart.iloc[::-1], x='Evidence score', y='Association', orientation='h', range_x=[0,1], color_discrete_sequence=['#17857e'], hover_data=['ID'])
                        fig.update_layout(height=max(330, 25*len(chart)+95), yaxis_title=None, margin=dict(l=0,r=5,t=15,b=0))
                        st.plotly_chart(fig, use_container_width=True)
                table(rows, 'associations', b, ('Record',))
                if detail:
                    with st.expander('Evidence source scores'):
                        table(detail, 'association_sources', b)
            raw_download(b, 'associations_raw')

elif panel == 'Population genetics':
    st.subheader('Population genetics')
    st.caption('GWAS Catalog curated study records. Gene mappings are not causal gene assignments. Study records can share participants; no demographic percentages are calculated in this version.')
    default = entity.get('name') if entity else term
    if mode == 'target':
        study_term = st.text_input('GWAS mapped gene symbol', value=default or term, key=f'gwas_gene_{term}')
        ontology = ''
    else:
        study_term = st.text_input('GWAS trait name', value=default or term, key=f'gwas_trait_{term}')
        ontology = st.text_input('GWAS trait ontology ID (optional; verify mapping independently)', key=f'gwas_id_{term}')
        st.caption('Open Targets and GWAS Catalog may use different ontology mappings. A text search is exploratory; confirm the phenotype in returned studies.')
    page = int(st.number_input('Study page (1 = first page)', min_value=1, max_value=100, value=1, step=1))-1
    if study_term.strip() or ontology.strip():
        b = fetch('gwas_studies', study_term.strip(), mode, ontology.strip(), page)
        if b:
            try:
                records = ev.collection(b['response'], 'studies')
                st.metric('Study records on this page', len(records))
                accessions = []
                studyrows = ev.display_rows(records)
                for row, rec in zip(studyrows, records):
                    accession = ev.study_accession(rec)
                    if accession:
                        row['Study record'] = 'https://www.ebi.ac.uk/gwas/studies/'+accession
                        accessions.append(accession)
                table(studyrows, 'gwas_studies', b, ('Study record',))
                if accessions:
                    a = st.selectbox('Inspect ancestry metadata for a study', ['Choose a study']+list(dict.fromkeys(accessions)))
                    if a != 'Choose a study':
                        ab = fetch('gwas_ancestries', a, 0)
                        if ab:
                            try:
                                ar = ev.collection(ab['response'], 'ancestries')
                                st.caption('First page of ancestry records; study-level metadata, not inferred participant ancestry.')
                                table(ev.display_rows(ar), 'gwas_ancestry', ab)
                            except ValueError as e:
                                st.warning(str(e))
                            raw_download(ab, 'gwas_ancestry_raw')
                elif records:
                    st.warning('Study accession could not be resolved automatically. Inspect the raw response.')
            except (ValueError, TypeError) as e:
                st.warning(str(e))
            raw_download(b, 'gwas_studies_raw')
    st.markdown('[Open GWAS Catalog directly](https://www.ebi.ac.uk/gwas/)')

elif panel == 'Therapeutic targets':
    st.subheader('Therapeutic targets')
    st.caption('Database-listed candidates and stages do not establish clinical benefit, regulatory approval for this disease, or therapeutic efficacy. Coverage and release dates vary.')
    if not entity:
        st.info('Select an entity to view therapeutic evidence.')
    else:
        b = fetch('clinical_data', entity['id'], mode)
        if b:
            data = b['response']
            if data is None:
                st.warning('Clinical candidate field unavailable.')
            else:
                rows = []
                for r in data.get('rows') or []:
                    drug = r.get('drug') or {}
                    did = drug.get('id')
                    rows.append({'Drug or candidate': drug.get('name'), 'Candidate record ID': r.get('id'), 'Drug ID': did, 'Clinical stage as returned': r.get('maxClinicalStage',r.get('phase')), 'Drug record': 'https://platform.opentargets.org/drug/'+did if did else None})
                st.metric('Records reported by source', data.get('count', 'Unknown'))
                st.caption(f'{len(rows)} records returned in this request; may be incomplete.')
                table(rows, 'clinical_candidates', b, ('Drug record',))
            raw_download(b, 'clinical_raw')
        if mode == 'target':
            st.markdown('#### Target tractability')
            t = fetch('tractability_data', entity['id'])
            if t:
                if t['response'] is None:
                    st.warning('Tractability field unavailable.')
                else:
                    table(ev.display_rows(t['response']), 'tractability', t)
                raw_download(t, 'tractability_raw')
        else:
            st.caption('To view tractability for a particular gene, switch to gene-first search.')

else:
    st.subheader('Supporting literature')
    st.caption('Independent literature search; these results are not automatically evidence for a particular Open Targets association. Review original publications.')
    escaped = re.sub(r'["\\]', ' ', term)
    with st.form('literature_'+term):
        query = st.text_input('Europe PMC search expression', value=f'"{escaped}"')
        sort = st.selectbox('Sort by', ['Relevance', 'Newest', 'Most cited'])
        n = st.select_slider('Maximum articles returned', [25, 50, 100], value=50)
        submitted = st.form_submit_button('Retrieve publications', type='primary')
    if submitted:
        st.session_state['lit_'+term] = (query,sort,n)
    if 'lit_'+term in st.session_state:
        q, s, n = st.session_state['lit_'+term]
        b = fetch('literature', q, s, n)
        if b:
            rows = ev.article_rows(b['response'])
            st.metric('Search matches reported by Europe PMC', b['response'].get('hitCount','Unknown'))
            st.caption(f'{len(rows)} records retrieved. The result set is not a systematic review or a complete evidence corpus.')
            table(rows, 'literature', b, ('Article',))
            raw_download(b, 'literature_raw')
    else:
        st.info('Choose Retrieve publications to run your search. Add synonyms or Boolean terms to refine it.')

st.divider()
st.caption('Prototype. No AI-generated biological claims, automatic evidence weighting, sex/age comparisons or individual-level data. Verify all results against original sources before using them in research.')
