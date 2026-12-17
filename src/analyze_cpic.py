from pathlib import Path
import ast
import pandas as pd
import matplotlib.pyplot as plt

PROJECT_DIR = Path(
    r"C:\Users\patil\Documents\Pharmacogenomics-Variant-Explorer-main"
)
RAW_DIR = PROJECT_DIR / "data" / "raw"
PROCESSED_DIR = PROJECT_DIR / "data" / "processed"
FIG_DIR = PROJECT_DIR / "results" / "figures"
TABLE_DIR = PROJECT_DIR / "results" / "tables"

for folder in [PROCESSED_DIR, FIG_DIR, TABLE_DIR]:
    folder.mkdir(parents=True, exist_ok=True)

pair = pd.read_csv(RAW_DIR / "cpic_pair.csv")
drug = pd.read_csv(RAW_DIR / "cpic_drug.csv")


# ==================================
# 1. CLEANING
# ==================================

print("Raw pairs:", len(pair))

removed_mask = pair["removed"].astype(str).str.lower() == "true"
print("Removed pairs:", int(removed_mask.sum()))
pair = pair[~removed_mask]

retired_mask = pair["cpiclevel"] == "Retired"
print("Retired-level pairs:", int(retired_mask.sum()))
pair = pair[~retired_mask].copy()

print("Pairs used for analysis:", len(pair))


def level_group(level):
    if level in ("A", "A/B", "B"):
        return "Actionable (A, A/B, B)"
    if level in ("B/C", "C/D"):
        return "Borderline (B/C, C/D)"
    if level in ("C", "D"):
        return "Not actionable (C, D)"
    return "Other"


pair["level_group"] = pair["cpiclevel"].apply(level_group)


# ==================================
# 2. ADD DRUG NAME AND DRUG CLASS (ATC)
# ==================================

ATC_NAMES = {
    "A": "Alimentary tract and metabolism",
    "B": "Blood",
    "C": "Cardiovascular",
    "D": "Dermatological",
    "G": "Genito-urinary and sex hormones",
    "H": "Systemic hormonal",
    "J": "Anti-infectives",
    "L": "Antineoplastic and immunomodulating",
    "M": "Musculo-skeletal",
    "N": "Nervous system",
    "P": "Antiparasitic",
    "R": "Respiratory",
    "S": "Sensory organs",
    "V": "Various",
    "Unknown": "Unknown",
}


def first_atc_letter(value):
    if pd.isna(value):
        return "Unknown"
    try:
        codes = ast.literal_eval(value)
    except (ValueError, SyntaxError):
        return "Unknown"
    if isinstance(codes, str):
        codes = [codes]
    if not codes:
        return "Unknown"
    return str(codes[0])[0].upper()


drug_info = drug[["drugid", "name", "atcid"]].drop_duplicates("drugid").copy()
drug_info["atc_letter"] = drug_info["atcid"].apply(first_atc_letter)
drug_info["drug_class"] = drug_info["atc_letter"].map(ATC_NAMES)

pair = pair.merge(
    drug_info[["drugid", "name", "drug_class"]],
    on="drugid", how="left"
)
pair = pair.rename(columns={"name": "drug_name"})

print("Pairs without drug name:", int(pair["drug_name"].isna().sum()))

pair.to_csv(PROCESSED_DIR / "cpic_pairs_clean.csv", index=False)


# ==================================
# 3. SUMMARY TABLES
# ==================================

print("\nUnique genes:", pair["genesymbol"].nunique())
print("Unique drugs:", pair["drugid"].nunique())

level_order = ["A", "A/B", "B", "B/C", "C", "C/D", "D"]
level_counts = (
    pair["cpiclevel"].value_counts().reindex(level_order).fillna(0).astype(int)
)
level_counts.to_csv(TABLE_DIR / "pairs_per_cpic_level.csv", header=["pairs"])

print("\nPairs per CPIC level:")
print(level_counts)

gene_summary = (
    pair.groupby("genesymbol")
    .agg(
        n_drugs=("drugid", "nunique"),
        n_actionable=(
            "level_group",
            lambda s: int(s.str.startswith("Actionable").sum())
        ),
    )
    .sort_values(["n_drugs", "n_actionable"], ascending=False)
)
gene_summary.to_csv(TABLE_DIR / "gene_summary.csv")

print("\nTop 10 genes by number of drugs:")
print(gene_summary.head(10))

drug_summary = (
    pair.groupby("drug_name")
    .agg(n_genes=("genesymbol", "nunique"))
    .sort_values("n_genes", ascending=False)
)
drug_summary.to_csv(TABLE_DIR / "drug_summary.csv")

print("\nTop 10 drugs by number of genes:")
print(drug_summary.head(10))

actionable = pair[pair["level_group"].str.startswith("Actionable")]
class_counts = actionable["drug_class"].value_counts()
class_counts.to_csv(TABLE_DIR / "actionable_pairs_by_drug_class.csv", header=["pairs"])

print("\nActionable pairs by drug class:")
print(class_counts)


# ==================================
# 4. FIGURES
# ==================================

# Figure 1: pairs per CPIC level
fig, ax = plt.subplots(figsize=(8, 5))
ax.bar(level_counts.index, level_counts.values, color="tab:blue")
for x, v in zip(level_counts.index, level_counts.values):
    ax.text(x, v + 3, str(v), ha="center", fontsize=9)
ax.set_xlabel("CPIC level")
ax.set_ylabel("Number of gene-drug pairs")
ax.set_title("Gene-drug pairs per CPIC level")
plt.tight_layout()
plt.savefig(FIG_DIR / "pairs_per_cpic_level.png", dpi=300)
plt.close()

# Figure 2: top 15 genes, stacked by level group
group_order = [
    "Actionable (A, A/B, B)",
    "Borderline (B/C, C/D)",
    "Not actionable (C, D)",
]
colors = ["tab:green", "tab:orange", "lightgray"]

top_genes = gene_summary.head(15).index
stack = (
    pair[pair["genesymbol"].isin(top_genes)]
    .groupby(["genesymbol", "level_group"])["drugid"]
    .nunique()
    .unstack(fill_value=0)
    .reindex(columns=group_order, fill_value=0)
    .loc[list(top_genes)[::-1]]
)

fig, ax = plt.subplots(figsize=(8, 7))
left = None
for col, color in zip(group_order, colors):
    ax.barh(
        stack.index, stack[col],
        left=left, color=color, label=col
    )
    left = stack[col] if left is None else left + stack[col]
ax.set_xlabel("Number of drug pairs")
ax.set_title("Top 15 genes by number of CPIC drug pairs")
ax.legend()
plt.tight_layout()
plt.savefig(FIG_DIR / "top_genes_by_drugs.png", dpi=300)
plt.close()

# Figure 3: drug classes of actionable pairs
fig, ax = plt.subplots(figsize=(8, 5))
cc = class_counts.sort_values()
ax.barh(cc.index, cc.values, color="tab:green")
ax.set_xlabel("Number of actionable pairs")
ax.set_title("Actionable gene-drug pairs by drug class (ATC)")
plt.tight_layout()
plt.savefig(FIG_DIR / "actionable_pairs_by_drug_class.png", dpi=300)
plt.close()

print("\nSaved tables to:", TABLE_DIR)
print("Saved figures to:", FIG_DIR)
print("Saved clean data to:", PROCESSED_DIR)