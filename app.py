from pathlib import Path
import pandas as pd
import streamlit as st
import matplotlib.pyplot as plt

PROJECT_DIR = Path(
    r"C:\Users\patil\Documents\Pharmacogenomics-Variant-Explorer-main"
)
DATA_FILE = PROJECT_DIR / "data" / "processed" / "cpic_pairs_clean.csv"

st.set_page_config(
    page_title="Pharmacogenomics Explorer", layout="wide"
)


@st.cache_data
def load_data():
    return pd.read_csv(DATA_FILE)


def bar(series, horizontal=False):
    fig, ax = plt.subplots(figsize=(7, 4))
    labels = series.index.astype(str)
    if horizontal:
        ax.barh(labels[::-1], series.values[::-1], color="tab:blue")
        ax.set_xlabel("Count")
    else:
        ax.bar(labels, series.values, color="tab:blue")
        ax.set_ylabel("Count")
        ax.set_ylim(bottom=0)
    plt.tight_layout()
    st.pyplot(fig)
    plt.close(fig)


df = load_data()

st.title("Pharmacogenomics Gene-Drug Explorer")
st.caption(
    "Data source: CPIC API (api.cpicpgx.org). "
    "Educational data exploration, not clinical advice."
)

# ---------- Sidebar filters ----------
st.sidebar.header("Filters")

groups = sorted(df["level_group"].dropna().unique())
sel_groups = st.sidebar.multiselect(
    "Evidence group", groups, default=groups
)

classes = sorted(df["drug_class"].dropna().unique())
sel_classes = st.sidebar.multiselect(
    "Drug class (ATC)", classes, default=classes
)

gene_query = st.sidebar.text_input("Search gene (e.g. CYP2D6)")

filtered = df[
    df["level_group"].isin(sel_groups)
    & df["drug_class"].isin(sel_classes)
]

if gene_query:
    filtered = filtered[
        filtered["genesymbol"].str.contains(
            gene_query, case=False, na=False
        )
    ]

if filtered.empty:
    st.warning("No pairs match the current filters.")
    st.stop()

# ---------- Summary numbers ----------
c1, c2, c3 = st.columns(3)
c1.metric("Gene-drug pairs", len(filtered))
c2.metric("Genes", filtered["genesymbol"].nunique())
c3.metric("Drugs", filtered["drugid"].nunique())

tab1, tab2, tab3, tab4 = st.tabs(
    ["Overview", "Gene lookup", "Drug lookup", "Data table"]
)

# ---------- Overview ----------
with tab1:
    level_order = ["A", "A/B", "B", "B/C", "C", "C/D", "D"]
    level_counts = (
        filtered["cpiclevel"]
        .value_counts()
        .reindex(level_order)
        .fillna(0)
        .astype(int)
    )

    st.subheader("Pairs per CPIC level")
    bar(level_counts)

    st.subheader("Top 15 genes by number of drugs")
    top_genes = (
        filtered.groupby("genesymbol")["drugid"]
        .nunique()
        .sort_values(ascending=False)
        .head(15)
    )
    bar(top_genes, horizontal=True)

    st.subheader("Pairs by drug class")
    bar(filtered["drug_class"].value_counts(), horizontal=True)

    st.info(
        "Note: gene totals include all CPIC levels, including "
        "C and D (not actionable). Use the Evidence group "
        "filter to see actionable pairs only."
    )

show_cols = [
    c for c in [
        "genesymbol", "drug_name", "cpiclevel", "level_group",
        "clinpgxlevel", "pgxtesting", "drug_class",
    ] if c in filtered.columns
]

# ---------- Gene lookup ----------
with tab2:
    genes = sorted(filtered["genesymbol"].unique())
    gene = st.selectbox("Select a gene", genes)
    sub = filtered[filtered["genesymbol"] == gene]
    st.write(f"*{gene}*: {len(sub)} drug pairs")
    st.dataframe(sub[show_cols].sort_values("cpiclevel"))

# ---------- Drug lookup ----------
with tab3:
    drugs = sorted(filtered["drug_name"].dropna().unique())
    drug_sel = st.selectbox("Select a drug", drugs)
    sub = filtered[filtered["drug_name"] == drug_sel]
    st.write(f"*{drug_sel}*: {len(sub)} gene pairs")
    st.dataframe(sub[show_cols].sort_values("cpiclevel"))

# ---------- Data table ----------
with tab4:
    st.dataframe(filtered[show_cols])
    st.download_button(
        "Download filtered data (CSV)",
        filtered[show_cols].to_csv(index=False),
        file_name="filtered_cpic_pairs.csv",
        mime="text/csv",
    )