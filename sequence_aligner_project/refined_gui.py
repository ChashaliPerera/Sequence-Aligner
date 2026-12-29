import streamlit as st
from sequenceaigner_group import SequenceAnalyzer  # Make sure this class is in SequenceAnalyzer.py
import os

# Streamlit UI
st.title("🔬 Biological Sequence Analyzer")

# Upload FASTA file
fasta_file = st.file_uploader("Upload a FASTA file", type=["fasta", "fa"])



if fasta_file is not None:
    # Save the uploaded file temporarily
    fasta_path = os.path.join("temp.fasta")
    with open(fasta_path, "wb") as f:
        f.write(fasta_file.read())

    # Detect sequence types
    st.subheader("🔍 Detected Sequence Types")
    seq_types = SequenceAnalyzer.detect_sequence_type(fasta_path)
    st.json(seq_types)

    # Input for output file name
    output_file = st.text_input("Enter output file name for pairwise alignment results", value="pairwise_alignment_output.txt")
    analyzer = SequenceAnalyzer(fasta_path, output_file)

    # Pairwise alignment section
    if st.button("🔗 Run Pairwise Alignment (All)"):
        analyzer.calculate_global_pairwise_similarity()


        # Display success message
        st.success(f"Pairwise alignment results saved to '{output_file}'")

        with open(output_file) as f:
            st.text_area("Pairwise Alignment Output", f.read(), height=300)

    # Histogram of sequence lengths
    if st.button("📊 Generate Sequence Length Histogram"):
        st.info("Displaying histograms for DNA, RNA, and Protein sequence lengths...")
            

        analyzer.seq_length_histogram()
        st.success("Displayed histograms successfully")

    # GC content plotting
    if st.button("🧬 Plot GC Content"):
        st.info("Generating GC content line plot...")
        analyzer.plot_gc_percentage()
        st.success("GC content plot displayed below in the GUI.")

    # Dot Plot
    dot_plot_run = st.checkbox("📌 Generate Dot Plots")
    if dot_plot_run:
        window = st.number_input("Enter window size for k-mer (dot plot)", min_value=1, max_value=20, value=7)
        if st.button("Generate Dot Plots"):
            st.info(f"Generating dot plots using k-mer window size = {window}...")
            analyzer.dot_plot(window=window)

    # Melting Temperature Calculation
    if st.button("🌡️ Calculate Melting Temperature"):
        st.info("Calculating melting temperatures for sequences...")
        result_text = SequenceAnalyzer.melting_temp_for_file(fasta_path)
        st.text_area("Melting Temperature Results", result_text, height=300)

    # Protein Sequence Analysis
    if st.button("🧪 Analyze Protein Sequences"):
        st.info("Analyzing protein sequences from the FASTA file...")
        protein_results = SequenceAnalyzer.analyze_protein_from_file(fasta_path)
        st.text_area("Protein Sequence Analysis Results", protein_results, height=400)

    # Run Multiple BLAST
    if st.button("🚀 Run BLAST for All Sequences"):
        st.info("Running BLAST... Please wait (may take time due to NCBI delays)")
        blast_results = SequenceAnalyzer.multiple_blast(fasta_path)
        st.text_area("BLAST Results Log", blast_results, height=400)

        with open("blast_sequences_output.xml", "rb") as f:
            st.download_button("📥 Download BLAST XML Output", f, file_name="blast_sequences_output.xml")

    # Analyze BLAST XML Output
    if st.button("📊 Analyze BLAST Output"):
        st.info("Parsing BLAST XML and generating summary...")
        result_log = SequenceAnalyzer.analyze_blast_output()
        st.text_area("BLAST Analysis Results", result_log, height=500)

        if os.path.exists("blast_summary.txt"):
            with open("blast_summary.txt", "rb") as f:
                st.download_button("📥 Download BLAST Summary", f, file_name="blast_summary.txt")






else:
    st.warning("Please upload a FASTA file to continue.")
