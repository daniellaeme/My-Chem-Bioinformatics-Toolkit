import streamlit as st
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw
from utils import get_descriptors, check_violations, plot_radar_chart

# App Configuration
st.set_page_config(page_title="SwissADMELite", layout="wide")
st.title("Drug Likeness Prediction (SwissADME-Lite)")
st.markdown("""
This app predicts **drug-likeness** by analysing:
1. **Lipinski's Rule of 5** (Oral bioavailability)
2. **Veber's Rules** (Membrane Permeability)
3. **QED Score** (Quantitative Estimate of Drug-Likeness)
""")

# Sidebar
with st.sidebar:
    st.header("Input")
    input_mode = st.radio("Choose Input Mode",["Single SMILES", "CSV Upload"])

smiles_input = None
csv_input = None

# For a single molecule
if input_mode == "Single SMILES":
    smiles_input = st.text_input("Enter SMILES", "CC(=O)Oc1ccccc1C(=O)O")
    st.caption("Example: Aspirin")

    if smiles_input:
        mol = Chem.MolFromSmiles(smiles_input)

        if mol:
            # Calculate
            metrics = get_descriptors(mol)
            violations = check_violations(metrics)
            n_violations = len(violations)

            st.divider()
            col_structure, col_stats, col_radar = st.columns([1, 1, 1.5])

            # Structure
            with col_structure:
                st.subheader("Molecule")
                img = Draw.MolToImage(mol, size=(250, 250))
                st.image(img)
                st.code(smiles_input, language="text")

            # Analysis
            with col_stats:
                st.subheader("Analysis")

                # QED Score (Gauge-like visualisaton)
                qed_color = "green" if metrics["QED"] > 0.6 else "orange" if metrics["QED"] > 0.4 else "red"
                st.markdown(f"**QED Score:** {qed_color}[{metrics['QED']:.2f}]")
                st.progress(metrics["QED"])

                if n_violations == 0:
                    st.success("0 violations (Ideal)")
                elif n_violations == 1:
                    st.warning("1 Violation (Acceptable)")
                else:
                    st.error(f"X{n_violations} Violations(Poor)")

                if violations:
                    st.write("**Specific Violations**")
                    for v in violations:
                        st.markdown(f"-X{v}")

            # Radar Chart
            with col_radar:
                st.subheader("Bioavailability Radar")
                fig = plot_radar_chart(metrics)
                st.plotly_chart(fig, use_container_width=True)

            st.divider()
            st.subheader("Raw Data")

            # Dataframe for Display
            df_metrics = pd.DataFrame([metrics])
            st.dataframe(df_metrics.style.format("{:.2f}"))

            with st.expander("What do these metrics mean?"):
                st.markdown("""
                **MW (Molecular Weight):** Should be <500 Da for easier absorption.\n
                **LogP (Lipophilicity):** Should be <5. High LogP means low solubility.\n
                **HBD/HBA:** Hydrogen bond donors/acceptors affect permeability.\n
                **TPSA:** Topological Polar Surface Area <140 is good for cell membranes.\n
                **QED:** A score from 0 (bad) to 1 (good) combining all properties.
                """)

        else:
            st.error("Invalid SMILES string. Please check your input.")

# For CSV Batch Upload
elif input_mode == "CSV Upload":
    st.subheader("Batch Screening")
    smiles_input = st.file_uploader("Upload CSV", type=["csv"])

    # Read the file
    if smiles_input:
        df = pd.read_csv(smiles_input)
        st.write("Preview:", df.head())
        # Select column for analysis
        smiles_col = st.selectbox("Select SMILES column:", df.columns)

        # The go-ahead
        if st.button("Calculate for All"):
            progress_bar = st.progress(0)
            results = []

            for index, row in df.iterrows():
                smiles = str(row[smiles_col])
                mol = Chem.MolFromSmiles(smiles)

                if mol:
                    data = get_descriptors(mol)
                    data['SMILES'] = smiles
                    results.append(data)

                progress_bar.progress((index + 1) / len(df))

            # Show Results
            if results:
                st.success("Calculation complete!")
                results_df = pd.DataFrame(results)

                # Reorder columns
                cols = ["SMILES"] + [c for c in results_df.columns if c != "SMILES"]
                results_df = results_df[cols]

                st.dataframe(results_df)

                # Download csv
                csv = results_df.to_csv(index=False).encode("utf-8")
                st.download_button("Download Results", csv, "results.csv", "text/csv")

            else:
                st.warning("No valid molecules found.")

