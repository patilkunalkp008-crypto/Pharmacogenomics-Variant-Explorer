
from pathlib import Path
import requests
import pandas as pd

PROJECT_DIR = Path(
    r"C:\Users\patil\Documents\Pharmacogenomics-Variant-Explorer-main"
)
RAW_DIR = PROJECT_DIR / "data" / "raw"
RAW_DIR.mkdir(parents=True, exist_ok=True)

BASE_URL = "https://api.cpicpgx.org/v1"

for table in ["pair", "drug", "gene"]:

    url = f"{BASE_URL}/{table}"

    print("\n==============================")
    print("TABLE:", table)
    print("==============================")

    try:
        response = requests.get(
            url, params={"limit": 10000}, timeout=60
        )
        response.raise_for_status()
    except Exception as error:
        print("Error:", error)
        continue

    df = pd.DataFrame(response.json())

    csv_path = RAW_DIR / f"cpic_{table}.csv"
    df.to_csv(csv_path, index=False)

    print("Rows:", len(df))
    print("Columns:", list(df.columns))
    print("Saved:", csv_path)

    if "cpiclevel" in df.columns:
        print("\nCPIC levels:")
        print(df["cpiclevel"].value_counts(dropna=False))

    print("\nFirst 3 rows:")
    print(df.head(3).to_string())
