"""Immune-cell RNA expression explorer. Uses published HPA data, never mock data."""
from datetime import datetime, timezone
from io import BytesIO
import hashlib
import re
import zipfile

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import requests
import streamlit as st

BASE = 'https://v25.proteinatlas.org'
SOURCE = BASE + '/humanproteome/single%2Bcell/immune%2Bcell/data'
MAPPING = BASE + '/download/proteinatlas.tsv.zip'
DATASETS = {
    'HPA (18 cell types + PBMC)': ('rna_immune_cell.tsv.zip', 'nTPM'),
    'Monaco et al. (29 cell types + PBMC)': ('rna_immune_cell_monaco.tsv.zip', 'nTPM'),
    'Schmiedel et al. (15 cell types)': ('rna_immune_cell_schmiedel.tsv.zip', 'TPM'),
}
PRESET = 'CRBN, DDB1, CUL4A, CUL4B, IKZF1, IKZF2, IKZF3, ZFP91, CSNK1A1, GSPT1, SALL4, ZBTB16, RAB28, FIZ1, MAP4K1, MAP4K3, MAP4K2'
ROLE = {**dict.fromkeys(['CRBN','DDB1','CUL4A','CUL4B'], 'CRL4-CRBN machinery'),
        **dict.fromkeys(['IKZF1','IKZF2','IKZF3','ZFP91','CSNK1A1','GSPT1','SALL4','ZBTB16','RAB28','FIZ1'], 'Reported compound-dependent neosubstrate'),
        **dict.fromkeys(['MAP4K1','MAP4K3','MAP4K2'], 'Intended target / related kinase comparator')}


def parse_genes(text):
    return list(dict.fromkeys(x.upper() for x in re.split(r'[,;\s]+', text.strip()) if x))


def read_zip(raw, wanted):
    with zipfile.ZipFile(BytesIO(raw)) as z:
        files = [x for x in z.namelist() if x.lower().endswith('.tsv') and not x.startswith('__MACOSX/')]
        if len(files) != 1:
            raise ValueError('Expected exactly one TSV in the HPA archive.')
        with z.open(files[0]) as f:
            return pd.read_csv(f, sep='\t', usecols=lambda c: c.strip() in wanted, low_memory=False)


def get_bytes(url):
    with requests.get(url, timeout=(12, 90), stream=True, headers={'User-Agent':'PrecisionBiologyExplorer/0.2'}) as res:
        res.raise_for_status()
        parts = []
        total = 0
        for part in res.iter_content(1024*256):
            total += len(part)
            if total > 45*1024*1024:
                raise ValueError('Download exceeds prototype size limit.')
            parts.append(part)
    raw = b''.join(parts)
    return raw, {'URL':url, 'Downloaded UTC':datetime.now(timezone.utc).isoformat(timespec='seconds'), 'SHA256':hashlib.sha256(raw).hexdigest()}


@st.cache_data(ttl=7*24*3600, show_spinner=False, max_entries=2)
def load_mapping():
    raw, prov = get_bytes(MAPPING)
    df = read_zip(raw, {'Gene', 'Ensembl', 'Gene name', 'Gene symbol'})
    if 'Ensembl' in df and 'Gene' in df:
        df = df[['Gene','Ensembl']].rename(columns={'Gene':'Symbol','Ensembl':'ID'})
    elif 'Gene' in df and 'Gene name' in df:
        df = df[['Gene name','Gene']].rename(columns={'Gene name':'Symbol','Gene':'ID'})
    else:
        raise ValueError('Unexpected HPA mapping columns: '+', '.join(df.columns))
    df = df.dropna().astype(str)
    df['Symbol'] = df['Symbol'].str.upper().str.strip()
    df = df[df['ID'].str.fullmatch(r'ENSG\d+')].drop_duplicates()
    if len(df)<10000:
        raise ValueError('HPA gene identifier mapping is unexpectedly small.')
    return df, prov


@st.cache_data(ttl=7*24*3600, show_spinner=False, max_entries=3)
def load_dataset(name):
    fname, unit = DATASETS[name]
    raw, prov = get_bytes(BASE + '/download/tsv/' + fname)
    df = read_zip(raw, {'Gene','Immune cell',unit})
    if not {'Gene','Immune cell',unit}.issubset(df.columns):
        raise ValueError('Unexpected HPA expression schema: '+', '.join(df.columns))
    df = df.rename(columns={'Gene':'ID','Immune cell':'Cell population',unit:'Expression'})
    df['Expression'] = pd.to_numeric(df['Expression'], errors='coerce')
    if (df['Expression'].dropna()<0).any():
        raise ValueError('Negative expression values in source.')
    if df.duplicated(['ID','Cell population']).any():
        raise ValueError('Duplicate gene and cell population entries; no averaging was applied.')
    return df, prov


def select_data(genes, mapping, expression):
    found, missing, ambiguous = [], [], []
    for gene in genes:
        if re.fullmatch(r'ENSG\d+', gene):
            ids = [gene]
            syms = mapping.loc[mapping.ID==gene,'Symbol'].unique()
            label = syms[0] if len(syms)==1 else gene
        else:
            ids = list(mapping.loc[mapping.Symbol==gene,'ID'].unique())
            label = gene
        if not ids:
            missing.append(gene); continue
        if len(ids)>1:
            ambiguous.append(gene); continue
        subset = expression.loc[expression.ID==ids[0]].copy()
        if subset.empty:
            missing.append(gene); continue
        subset['Gene'] = label
        subset['Role in example panel'] = ROLE.get(label,'User-selected gene')
        found.append(subset)
    if not found:
        return pd.DataFrame(),missing,ambiguous
    result = pd.concat(found, ignore_index=True).drop_duplicates(['Gene','ID','Cell population'])
    return result,missing,ambiguous


def render():
    st.header('Immune-cell expression')
    st.caption('Compare human immune-cell RNA abundance for any gene panel. One published cohort at a time.')
    st.info('RNA abundance is not protein abundance, substrate recruitment, degradation efficiency or treatment response. The CRBN panel is illustrative and compound-dependent; no prediction of co-degradation is made.')
    st.markdown(f'[Human Protein Atlas source datasets and methods]({SOURCE}) · [CRBN neosubstrate mapping study (2025)](https://doi.org/10.1038/s41467-025-62829-0)')
    with st.form('immune_panel_form'):
        dataset = st.selectbox('Expression dataset', list(DATASETS))
        text = st.text_area('Gene symbols or Ensembl gene IDs (comma or space separated)', value=PRESET, height=105)
        submitted = st.form_submit_button('Compare expression',type='primary')
    if submitted:
        genes = parse_genes(text)
        if not genes or len(genes)>100 or any(not re.fullmatch(r'[A-Z0-9_.-]+',g) for g in genes):
            st.warning('Enter 1 to 100 valid gene symbols or Ensembl IDs.'); return
        st.session_state['immune_panel_request'] = (dataset, genes)
    if 'immune_panel_request' not in st.session_state:
        st.caption('The starting list contains CRL4-CRBN machinery, selected reported neosubstrates, and MAP4K comparators. Edit it freely or replace it with any gene list.')
        return
    dataset, genes = st.session_state['immune_panel_request']
    unit = DATASETS[dataset][1]
    try:
        with st.spinner('Downloading and filtering the published HPA datasets (cached after first load)...'):
            mapping, mp = load_mapping()
            expression, ep = load_dataset(dataset)
            data, missing, ambiguous = select_data(genes,mapping,expression)
    except Exception as exc:
        st.error(f'Could not load the source data: {exc}')
        st.caption('No values have been substituted. A download failure does not mean a gene is absent.')
        return
    st.caption(f'Active dataset: {dataset} | HPA archive v25 | Unit: {unit}')
    if missing: st.warning('No source expression records or unresolved symbols: '+', '.join(missing))
    if ambiguous: st.warning('Ambiguous symbol mappings; use Ensembl IDs: '+', '.join(ambiguous))
    if data.empty:
        st.warning('No matched expression rows.'); return
    labels = list(dict.fromkeys(data.Gene))
    if data.duplicated(['Gene','Cell population']).any():
        st.error('More than one identifier mapped to a displayed gene. Please use unambiguous gene IDs.'); return
    all_cells = sorted(data['Cell population'].unique(), key=lambda x: ('pbmc' in x.lower(),x.lower()))
    chosen = st.multiselect('Immune cell populations', all_cells, default=[x for x in all_cells if 'pbmc' not in x.lower()], key='immune_cells_'+dataset)
    if not chosen: st.info('Select at least one population.'); return
    filtered = data[data['Cell population'].isin(chosen)].copy()
    mat = filtered.pivot(index='Gene',columns='Cell population',values='Expression').reindex(index=labels,columns=chosen)
    scale = st.radio('Heatmap colour scale', ['log10(expression + 1)','Untransformed expression','Relative to each gene maximum (%)'], horizontal=True)
    if scale=='log10(expression + 1)':
        z = np.log10(mat+1); legend=f'log10({unit}+1)'
    elif scale=='Relative to each gene maximum (%)':
        maxs = mat.max(axis=1)
        z = mat.div(maxs.where(maxs>0), axis=0)*100; legend='% of selected-cell maximum'
        st.caption('Relative colours compare populations within each gene, not abundance between genes. All-zero genes are undefined on this scale.')
    else: z=mat; legend=unit
    fig=go.Figure(go.Heatmap(x=mat.columns.tolist(), y=mat.index.tolist(), z=z.to_numpy(), customdata=mat.to_numpy(), colorscale='Viridis', zmin=0, colorbar={'title':legend}, hovertemplate='Gene: %{y}<br>Population: %{x}<br>Raw '+unit+': %{customdata:.3g}<br>Colour value: %{z:.3g}<extra></extra>',hoverongaps=False))
    fig.update_layout(height=max(450,len(mat)*27+180), margin=dict(l=0,r=5,t=15,b=10), xaxis={'tickangle':-45,'title':None}, yaxis={'autorange':'reversed','title':None})
    st.plotly_chart(fig,use_container_width=True,config={'toImageButtonOptions':{'format':'svg','filename':'immune_cell_expression'}})
    st.caption('Blank cells are missing or undefined, not zero. Hover to see source RNA values. Use the graph toolbar to export SVG.')
    st.subheader('Source values')
    st.dataframe(mat,use_container_width=True)
    out=filtered.copy()
    out['Unit']=unit; out['Dataset']=dataset; out['HPA archive']='v25'; out['Source URL']=ep['URL']; out['Downloaded UTC']=ep['Downloaded UTC']; out['SHA256']=ep['SHA256']
    out['Mapping URL']=mp['URL']; out['Mapping SHA256']=mp['SHA256']
    st.download_button('Download expression data (CSV)',out.to_csv(index=False).encode('utf-8'),'immune_cell_expression.csv','text/csv')
    with st.expander('Gene identities and roles in the example panel'):
        ids=filtered[['Gene','ID','Role in example panel']].drop_duplicates().copy()
        ids['HPA record']=ids.ID.map(lambda x:BASE+'/'+x+'/immune%2Bcell')
        st.dataframe(ids,hide_index=True,column_config={'HPA record':st.column_config.LinkColumn('HPA record',display_text='Open source')})
    with st.expander('Source provenance and limitations'):
        st.json({'expression':ep,'identifier mapping':mp,'units':unit,'selected genes':genes,'selected populations':chosen})
        st.write('Datasets are independently processed. Do not compare TPM and nTPM across cohorts as absolute equivalents. These are bulk RNA-seq summaries of sorted populations; they do not provide donor-level uncertainty, sex or age stratification, or measurements of degradation. Activated populations are dataset-specific.')
