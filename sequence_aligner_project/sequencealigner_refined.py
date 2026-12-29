from Bio import SeqIO,pairwise2
from Bio.pairwise2 import format_alignment
import matplotlib.pyplot as plt
from Bio.SeqUtils import gc_fraction
from Bio.SeqUtils import MeltingTemp as mt
from Bio import Entrez
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.Blast import NCBIWWW
from Bio.SeqIO import parse
from Bio.Blast import NCBIXML
import matplotlib.pyplot as plt
import streamlit as st

import time


Entrez.email = "chashali@gmail.com"

class SequenceAnalyzer:
    """Detects the type of Biological sequence : DNA, RNA or PROTEIN"""

    @staticmethod
    def detect_sequence_type(fasta_file):
        """Detects the type of Biological sequence : DNA, RNA or PROTEIN"""
        import string
        sequence_types = {}

        try:
            with open(fasta_file, "r") as file:
                for record in SeqIO.parse(file, "fasta"):
                    sequence = str(record.seq).upper()
                    sequence_id = record.id

                    dna_bases = set("ATGC")
                    rna_bases = set("AUGC")
                    protein_letters = set(string.ascii_uppercase)  # Accept all capital letters

                    seq_chars = set(sequence)

                    if seq_chars.issubset(dna_bases):
                        sequence_type = "dna"
                    elif seq_chars.issubset(rna_bases):
                        sequence_type = "rna"
                    elif seq_chars & protein_letters:  # If it contains any protein characters
                        sequence_type = "protein"
                    else:
                        sequence_type = "unknown"

                    sequence_types[sequence_id] = sequence_type

        except FileNotFoundError:
            print(f"File '{fasta_file}' not found.")
            print("==============================================\n\n")
            return None

        return sequence_types



    """Performs global sequence alignment for biological sequences"""
    def __init__(self, fasta_file,output_file):
        self.fasta_file = fasta_file
        self.output_file = output_file

    def calculate_global_pairwise_similarity(self):
        """
        Calculates the global pairwise similarity score between similar sequence types
        in a FASTA file, writes the results to an output file, and prints the best alignment.
        """
        try:
            # Detect sequence type
            sequence_types = SequenceAnalyzer.detect_sequence_type(self.fasta_file)

            # Read sequences from FASTA file
            sequences = [record for record in SeqIO.parse(self.fasta_file, "fasta")]

            if len(sequences) < 2:
                st.error("Error: At least 2 sequences are required for pairwise similarity calculation.")
                return

            # Open output file for writing
            with open(self.output_file, "w") as f:


                f.write("Pairwise Global Similarity Scores\n" + "=" * 40 + "\n")



                # Compare all sequence pairs
                for i in range(len(sequences)):

                


                    for j in range(i + 1, len(sequences)):  # Avoid duplicate comparisons
                        seq1 = sequences[i]
                        seq2 = sequences[j]

                        # Ensure sequences are of the same type before aligning
                        if sequence_types[seq1.id] == sequence_types[seq2.id]:
                            alignments = pairwise2.align.globalxx(seq1.seq, seq2.seq)

                            # Get the best alignment (highest score)
                            best_alignment = max(alignments, key=lambda aln: aln.score)

                            # Write alignment score to file
                            f.write(f"{seq1.id} ({sequence_types[seq1.id]}) vs "
                                    f"{seq2.id} ({sequence_types[seq2.id]}): Score = {best_alignment.score}\n")

                            print(f"\nBest Alignment between {seq1.id} and {seq2.id}:\n" + "=" * 40)

                            # Print and write only the best alignment
                            formatted_alignment = format_alignment(*best_alignment)
                            print(formatted_alignment)
                            f.write(formatted_alignment + "\n")

                        else:
                            f.write(f"{seq1.id} ({sequence_types[seq1.id]}) vs "
                                    f"{seq2.id} ({sequence_types[seq2.id]}): Cannot be aligned (different types)\n")

            print(f"Results saved to {self.output_file}")
            print("==============================================\n\n")

        except FileNotFoundError as e:
            print(f"Error: The specified file was not found. Details: {e}")
            print("==============================================\n\n")

    def seq_length_histogram(self):
        """Plots histograms for sequence lengths of DNA, RNA and PROTEINS and displays them in Streamlit GUI."""
        try:
            dna_lengths = []
            rna_lengths = []
            protein_lengths = []

            sequence_types = SequenceAnalyzer.detect_sequence_type(self.fasta_file)
            for record in SeqIO.parse(self.fasta_file, "fasta"):
                seq_type = sequence_types[record.id]
                if seq_type == "dna":
                    dna_lengths.append(len(record))
                elif seq_type == "rna":
                    rna_lengths.append(len(record))
                else:
                    protein_lengths.append(len(record))

            # Plotting DNA sequence lengths
            if dna_lengths:
                plt.figure()
                plt.hist(dna_lengths, bins=20, color='blue', alpha=0.7)
                plt.title(f"{len(dna_lengths)} DNA sequences\nLengths {min(dna_lengths)} to {max(dna_lengths)}")
                plt.xlabel("Sequence length (bp)")
                plt.ylabel("Count")
                st.pyplot(plt.gcf())

            # Plotting mRNA sequence lengths
            if rna_lengths:
                plt.figure()
                plt.hist(rna_lengths, bins=20, color='orange', alpha=0.7)
                plt.title(f"{len(rna_lengths)} mRNA sequences\nLengths {min(rna_lengths)} to {max(rna_lengths)}")
                plt.xlabel("Sequence length (nt)")
                plt.ylabel("Count")
                st.pyplot(plt.gcf())

            # Plotting protein sequence lengths
            if protein_lengths:
                plt.figure()
                plt.hist(protein_lengths, bins=20, color='green', alpha=0.7)
                plt.title(
                    f"{len(protein_lengths)} Protein sequences\nLengths {min(protein_lengths)} to {max(protein_lengths)}")
                plt.xlabel("Sequence length (aa)")
                plt.ylabel("Count")
                st.pyplot(plt.gcf())

        except FileNotFoundError as e:
            st.error(f"Error: The specified file was not found. Details: {e}")

    def plot_gc_percentage(self):
        """Plots the gc percentage for all DNA and RNA sequences in a fasta file and displays it in the Streamlit GUI."""
        try:
            gc_values_dna = []
            gc_values_rna = []
            sequence_types = SequenceAnalyzer.detect_sequence_type(self.fasta_file)

            # Iterate through each sequence in the file
            for record in SeqIO.parse(self.fasta_file, "fasta"):
                # Determine the type of sequence (DNA or mRNA)
                seq_type = sequence_types.get(record.id)

                # If the sequence is DNA, calculate the GC content
                if seq_type == "dna":
                    gc_content = 100 * gc_fraction(record.seq)
                    gc_values_dna.append(gc_content)
                # If the sequence is mRNA, calculate the GC content
                elif seq_type == "rna":
                    gc_content = 100 * gc_fraction(record.seq)
                    gc_values_rna.append(gc_content)

            # Sorting the GC values for better visualization
            gc_values_dna.sort()
            gc_values_rna.sort()

            # Plotting GC content for DNA sequences
            if gc_values_dna:
                plt.plot(range(len(gc_values_dna)), gc_values_dna, label="DNA Sequences", color='blue', marker='o',
                         linestyle='-', markersize=5)

            # Plotting GC content for RNA sequences
            if gc_values_rna:
                plt.plot(range(len(gc_values_rna)), gc_values_rna, label="RNA Sequences", color='green', marker='^',
                         linestyle='-', markersize=5)

            # Adding labels and title
            plt.title("GC Content of Sequences")
            plt.xlabel("Sequence Index")
            plt.ylabel("GC Content (%)")
            plt.legend()

            #  Show the plot inside the GUI
            st.pyplot(plt.gcf())  # <- Replace plt.show() with this

        except FileNotFoundError as e:
            st.error(f"Error: The specified file was not found. Details: {e}")



    def dot_plot(self, window=7):
        """Generates dot plots for all possible pairs of sequences in a multi-FASTA file and displays them in Streamlit."""
        try:
            with open(self.fasta_file) as handle:
                records = list(SeqIO.parse(handle, "fasta"))

            if len(records) < 2:
                st.warning("Need at least two sequences to create dot plots.")
                return

            def create_dict(seq):
                return {seq[i:i + window]: i for i in range(len(seq) - window)}

            sequence_types = SequenceAnalyzer.detect_sequence_type(self.fasta_file)

            for i in range(len(records)):
                for j in range(i + 1, len(records)):
                    seq1, seq2 = str(records[i].seq.upper()), str(records[j].seq.upper())

                    seq1_type = sequence_types.get(records[i].id)
                    seq2_type = sequence_types.get(records[j].id)

                    # If sequence types differ, notify and continue
                    if seq1_type != seq2_type:
                        st.warning(
                            f"Skipped: {records[i].id} ({seq1_type}) vs {records[j].id} ({seq2_type}) — different sequence types.")
                        continue

                    dict_one = create_dict(seq1)
                    dict_two = create_dict(seq2)

                    matches = set(dict_one.keys()).intersection(dict_two.keys())

                    if not matches:
                        x, y = [], []
                        message = f"No matching k-mers found for {records[i].id} and {records[j].id} (window = {window})"
                        st.warning(message)
                    else:
                        x = [dict_one[match] for match in matches]
                        y = [dict_two[match] for match in matches]
                        message = f"{len(matches)} matching k-mers found"

                    # Plot
                    fig, ax = plt.subplots(figsize=(8, 6))
                    ax.scatter(x, y, alpha=0.6, color='purple', s=10)
                    ax.set_xlabel(f"{records[i].id} (len {len(seq1)})")
                    ax.set_ylabel(f"{records[j].id} (len {len(seq2)})")
                    ax.set_title(f"Dot Plot: {records[i].id} vs {records[j].id} | {message}")
                    ax.grid(True)
                    st.pyplot(fig)

        except FileNotFoundError as e:
            st.error(f"File not found: {e}")

    @staticmethod
    def melting_temp_for_file(fasta_file):
        """Calculates melting temperature for DNA and RNA sequences in a file and returns results as a string."""
        try:
            results = ""
            sequence_types = SequenceAnalyzer.detect_sequence_type(fasta_file)

            for record in SeqIO.parse(fasta_file, "fasta"):
                seq_type = sequence_types.get(record.id, None)
                sequence = str(record.seq)

                if seq_type == "dna":
                    temp = mt.Tm_NN(sequence, nn_table=mt.DNA_NN1)
                    results += f"Melting temperature for {record.id} (DNA): {temp:.2f} °C\n"
                elif seq_type == "rna":
                    temp = mt.Tm_NN(sequence, nn_table=mt.RNA_NN1)
                    results += f"Melting temperature for {record.id} (RNA): {temp:.2f} °C\n"
                else:
                    results += f"Sequence type for {record.id} is unknown or unsupported to calculate melting temperature.\n"

            return results

        except FileNotFoundError as e:
            return f"Error: The specified file was not found.\nDetails: {e}"
        except Exception as e:
            return f"Error: An unexpected error occurred.\nDetails: {e}"

    @staticmethod
    def analyze_protein_from_file(fasta_file):
        """Analyzes protein sequences in a file and returns results as a string."""
        try:
            results = ""
            sequence_types = SequenceAnalyzer.detect_sequence_type(fasta_file)

            for record in SeqIO.parse(fasta_file, "fasta"):
                seq_type = sequence_types.get(record.id, None)

                if seq_type == "protein":
                    sequence = record.seq
                    X = ProteinAnalysis(sequence)
                    results += f"🔬 Analyzing {record.id} (Protein):\n"
                    results += f"Amino Acid Count (A): {X.count_amino_acids().get('A', 0)}\n"
                    results += f"Amino Acid Count (E): {X.count_amino_acids().get('E', 0)}\n"
                    results += f"Percentage of A: {X.get_amino_acids_percent().get('A', 0):.2f}\n"
                    results += f"Percentage of L: {X.get_amino_acids_percent().get('L', 0):.2f}\n"
                    results += f"Molecular weight: {X.molecular_weight():.2f} Da\n"
                    results += f"Aromaticity: {X.aromaticity():.2f}\n"
                    results += f"Instability Index: {X.instability_index():.2f}\n"
                    results += f"Isoelectric Point (pI): {X.isoelectric_point():.2f}\n"
                    helix, turn, sheet = X.secondary_structure_fraction()
                    results += f"Helix content: {helix:.2f}\n"
                    epsilon_reduced, epsilon_oxidized = X.molar_extinction_coefficient()
                    results += f"Extinction Coefficient (reduced cysteines): {epsilon_reduced}\n"
                    results += f"Extinction Coefficient (oxidized cysteines): {epsilon_oxidized}\n"
                else:
                    results += f" {record.id} is not a protein sequence, skipping.\n"

                results += "----------------------------------------\n\n"

            return results

        except FileNotFoundError as e:
            return f" File not found: {e}"
        except Exception as e:
            return f"An unexpected error occurred: {e}"

    @staticmethod
    def multiple_blast(val):
        """Performs BLAST on multiple sequences and returns log messages as a string."""
        logs = ""
        try:
            sequence_types = SequenceAnalyzer.detect_sequence_type(val)

            with open(val) as fasta_file:
                seq_records = list(parse(fasta_file, 'fasta'))

            with open("blast_sequences_output.xml", "w") as file2:
                for record in seq_records:
                    seq_id = record.id
                    seq_type = sequence_types.get(seq_id, "").lower()

                    try:
                        if seq_type in ("dna", "mrna", "rna"):
                            logs += f"🔍 Running BLASTN on {seq_id}...\n"
                            result_handle = NCBIWWW.qblast("blastn", "nt", record.seq)
                        elif seq_type == "protein":
                            logs += f"🔍 Running BLASTP on {seq_id}...\n"
                            result_handle = NCBIWWW.qblast("blastp", "nr", record.seq)
                        else:
                            logs += f" Skipping {seq_id}: Unknown sequence type '{seq_type}'\n"
                            continue

                        file2.write(result_handle.read())
                        result_handle.close()
                        logs += f" BLAST complete for {seq_id}.\n\n"

                        time.sleep(5)  # Polite delay

                    except Exception as e:
                        logs += f" Failed to BLAST {seq_id}: {e}\n\n"
                        continue

            logs += " All results saved to **blast_sequences_output.xml**.\n"
            return logs

        except Exception as e:
            return f" Error reading or processing file: {e}"

    @staticmethod
    def analyze_blast_output(xml_file="blast_sequences_output.xml", e_value_thresh=1e-5,
                             summary_file="blast_summary.txt"):
        """
        Parses the BLAST XML file and filters hits based on E-value threshold.
        Returns a string for GUI display and saves top hits to summary file.
        """
        log = ""
        try:
            with open(xml_file) as result_handle:
                blast_records = NCBIXML.parse(result_handle)

                with open(summary_file, "w") as summary:
                    summary.write("Query ID, Top Hit Description, E-value, Bit Score, Identity (%)\n")
                    summary.write("=" * 80 + "\n\n")

                    for blast_record in blast_records:
                        query_id = blast_record.query
                        log += f"\n🔍 === Results for {query_id} ===\n"

                        if not blast_record.alignments:
                            log += " No hits found.\n"
                            summary.write(f"{query_id}\nNo hits found\n\n")
                            continue

                        top_hit_found = False
                        for alignment in blast_record.alignments:
                            for hsp in alignment.hsps:
                                if hsp.expect < e_value_thresh:
                                    identity_pct = (hsp.identities / hsp.align_length) * 100
                                    log += f"Hit: {alignment.hit_def}\n"
                                    log += f"  E-value: {hsp.expect:.2e}\n"
                                    log += f"  Bit score: {hsp.bits:.1f}\n"
                                    log += f"  Identity: {hsp.identities}/{hsp.align_length} ({identity_pct:.2f}%)\n"
                                    log += "-" * 40 + "\n"

                                    if not top_hit_found:
                                        summary.write(
                                            f"Query ID: {query_id}\nTop Hit Description: {alignment.hit_def}\n"
                                            f"E-value: {hsp.expect:.2e}\nBit Score: {hsp.bits:.1f}\n"
                                            f"Identity (%): {identity_pct:.2f}\n\n"
                                        )
                                        top_hit_found = True

            log += f"\nSummary of top hits saved to: {summary_file}\n"
            return log

        except FileNotFoundError:
            return f" File '{xml_file}' not found."
        except Exception as e:
            return f" Error parsing BLAST results: {e}"









