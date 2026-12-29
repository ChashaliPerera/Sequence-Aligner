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


class PairwiseAlignment:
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

    def calculate_global_pairwise_similarity_all(self):
        """
        Calculates the global pairwise similarity score between all sequences
        in a FASTA file, writes the results to an output file, and prints the best alignment.
        """
        try:
            # Read sequences from FASTA file
            sequences = [record for record in SeqIO.parse(self.fasta_file, "fasta")]

            # Open output file for writing
            with open(self.output_file, "w") as f:
                f.write("Pairwise Global Similarity Scores\n" + "=" * 40 + "\n")

                # Compare all sequence pairs without checking types
                for i in range(len(sequences)):
                    for j in range(i + 1, len(sequences)):  # Avoid duplicate comparisons
                        seq1 = sequences[i]
                        seq2 = sequences[j]

                        # Perform global alignment
                        alignments = pairwise2.align.globalxx(seq1.seq, seq2.seq)

                        # Get the best alignment (highest score)
                        best_alignment = max(alignments, key=lambda aln: aln.score)

                        # Write alignment score to file
                        f.write(f"{seq1.id} vs {seq2.id}: Score = {best_alignment.score}\n")

                        print(f"\nBest Alignment between {seq1.id} and {seq2.id}:\n" + "=" * 40)

                        # Print and write only the best alignment
                        formatted_alignment = format_alignment(*best_alignment)
                        print(formatted_alignment)
                        f.write(formatted_alignment + "\n")

            print(f"Results saved to {self.output_file}")
            print("==============================================\n\n")

        except FileNotFoundError as e:
            print(f"Error: The specified file was not found. Details: {e}")
            print("==============================================\n\n")

    def seq_length_histogram(self):
        """Plots histograms for sequence lengths of DNA, RNA and PROTEINS."""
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
                plt.hist(dna_lengths, bins=20, color='blue', alpha=0.7)
                plt.title(f"{len(dna_lengths)} DNA sequences\nLengths {min(dna_lengths)} to {max(dna_lengths)}")
                plt.xlabel("Sequence length (bp)")
                plt.ylabel("Count")
                plt.show()

            # Plotting mRNA sequence lengths
            if rna_lengths:
                plt.hist(rna_lengths, bins=20, color='orange', alpha=0.7)
                plt.title(f"{len(rna_lengths)} mRNA sequences\nLengths {min(rna_lengths)} to {max(rna_lengths)}")
                plt.xlabel("Sequence length (nt)")
                plt.ylabel("Count")
                plt.show()

            # Plotting protein sequence lengths
            if protein_lengths:
                plt.hist(protein_lengths, bins=20, color='green', alpha=0.7)
                plt.title(
                    f"{len(protein_lengths)} Protein sequences\nLengths {min(protein_lengths)} to {max(protein_lengths)}")
                plt.xlabel("Sequence length (aa)")
                plt.ylabel("Count")
                plt.show()

        except FileNotFoundError as e:
            print(f"Error: The specified file was not found. Details: {e}")

    def plot_gc_percentage(self):
        """Plots the gc percentage for all DNA and RNA sequences in a fasta file."""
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

            # Show the plot
            plt.show()

        except FileNotFoundError as e:
            print(f"Error: The specified file was not found. Details: {e}")

    def dot_plot(self, window=7):
        """
        Generates dot plots for all possible pairs of sequences in a multi-FASTA file.
        Prompts the user again if sequences are not of the same type.
        """
        try:
            with open(self.fasta_file) as handle:
                records = list(SeqIO.parse(handle, "fasta"))

            if len(records) < 2:
                print("Need at least two sequences to create dot plots.")
                return

            def create_dict(seq):
                """
                Creates a dictionary of k-mers from the sequence
                with keys as k-mers and values as their positions.
                """
                return {seq[i:i + window]: i for i in range(len(seq) - window)}

            # Compare all sequence pairs
            for i in range(len(records)):
                for j in range(i + 1, len(records)):  # Avoid duplicate comparisons
                    seq1, seq2 = str(records[i].seq.upper()), str(records[j].seq.upper())

                    # Check if both sequences are of the same type
                    seq1_type = SequenceAnalyzer.detect_sequence_type(self.fasta_file).get(records[i].id)
                    seq2_type = SequenceAnalyzer.detect_sequence_type(self.fasta_file).get(records[j].id)

                    if seq1_type != seq2_type:
                        user_input = input(
                            f"Sequences {records[i].id} and {records[j].id} are of different types ({seq1_type} vs {seq2_type}). Do you want to continue plotting them? (y/n): ").lower()
                        if user_input != 'y':
                            print(f"Skipping dot plot for {records[i].id} and {records[j].id}.")
                            continue

                    dict_one = create_dict(seq1)
                    dict_two = create_dict(seq2)

                    matches = set(dict_one.keys()).intersection(dict_two.keys())

                    if not matches:
                        print(
                            f"No matching k-mers found for {records[i].id} and {records[j].id} with window size {window}.")
                        user_input = input("Do you still want to generate an empty dot plot? (y/n): ").lower()
                        if user_input != 'y':
                            continue
                        x, y = [], []
                    else:
                        x = [dict_one[match] for match in matches]
                        y = [dict_two[match] for match in matches]

                    # Plot (even if empty)
                    plt.figure(figsize=(8, 6))
                    plt.scatter(x, y, alpha=0.6, color='purple', s=10)
                    plt.xlabel(f"{records[i].id} (length {len(seq1)})")
                    plt.ylabel(f"{records[j].id} (length {len(seq2)})")
                    plt.title(f"Dot Plot: {records[i].id} vs {records[j].id}\nWindow size = {window}")
                    plt.grid(True)
                    plt.show()

        except FileNotFoundError as e:
            print(f"Error: The specified file was not found. Details: {e}")


class SequenceRetriever:
    """Retrieves sequences from Genbank based on User input"""

    @staticmethod
    def retrieving_seq():
        try:
            # List of GenBank IDs
            # NM_000207.3
            # prompting the user to give an input
            val = input("Enter your GenBank nucleotide ID to retrieve sequence: ")
            # fetches the GenBank record for the given ID from the nucleotide database
            handle = Entrez.efetch(db="nucleotide", id=val, rettype="gb", retmode="text")
            # reads the GenBank data from the handle and creates a SeqRecord object
            record = SeqIO.read(handle, "genbank")
            # free up system resources
            handle.close()

            file_name = f"{val}.fasta"
            with open(file_name, "w") as output_handle:
                print(SeqIO.write(record, output_handle, "fasta"))

            print(f"Sequence saved as {file_name}")
            print("==============================================\n\n")

        except Exception as e:
            print(f"Error: Unable to retrieve the sequence. Please check the GenBank ID and try again. Details: {e}")



class AnalyzeNucleotide:

    """Analyzing the given nucleotide sequence"""

    @staticmethod
    def melting_temp():
        """Calculates melting temperature for DNA and RNA sequences after retrieving sequence from genbank."""
        try:
            sequence = ""
            # NM_000207.3
            from Bio.Seq import Seq
            val = input("Enter your nucleotide sequence ID to get melting temperature: ")
            handle = Entrez.efetch(db="nucleotide", id=val, rettype="gb", retmode="text")
            # reads the GenBank data from the handle and creates a SeqRecord object
            record = SeqIO.read(handle, "genbank")

            for line in record:
                if not line.lstrip().startswith('>'):
                    sequence += line.strip()

            print(f"Melting temperature is: {mt.Tm_NN(sequence, nn_table=mt.DNA_NN1):.2f}")  # Breslauer '86
            print("==============================================\n\n")

        except Exception as e:
            print(
                f"Error: Unable to retrieve the sequence or calculate melting temperature. Please check the nucleotide sequence ID and try again. Details: {e}")

    @staticmethod
    def melting_temp_for_file():
        """Calculates melting temperature for DNA and RNA sequences in a file."""
        try:
            fasta_file = input("Enter your Fasta file to calculate melting temperatures: ")
            # Assuming SequenceAnalyzer.detect_sequence_type is available to use
            sequence_types = SequenceAnalyzer.detect_sequence_type(fasta_file)

            for record in SeqIO.parse(fasta_file, "fasta"):
                seq_type = sequence_types.get(record.id, None)

                if seq_type == "dna":  # DNA Sequence
                    sequence = str(record.seq)
                    print(f"Melting temperature for {record.id} (DNA): {mt.Tm_NN(sequence, nn_table=mt.DNA_NN1):.2f}")
                elif seq_type == "rna":  # mRNA Sequence
                    sequence = str(record.seq)
                    print(f"Melting temperature for {record.id} (RNA): {mt.Tm_NN(sequence, nn_table=mt.RNA_NN1):.2f}")
                else:
                    print(
                        f"Sequence type for {record.id} is unknown or not supported for melting temperature calculation.")
            print("==============================================\n\n")

        except FileNotFoundError as e:
            print(f"Error: The specified file was not found. Details: {e}")
        except Exception as e:
            print(f"Error: An unexpected error occurred. Details: {e}")

class ProteinAnalysisTool:
    @staticmethod
    def analyze_protein():
        """Calculates protein properties after retrieving sequence from GenBank"""
        try:
            # AAK43967.1

            from Bio.Seq import Seq
            val = input("Enter your protein sequence ID to analyze protein: ")
            handle = Entrez.efetch(db="protein", id=val, rettype="gb", retmode="text")
            # reads the GenBank data from the handle and creates a SeqRecord object
            record = SeqIO.read(handle, "genbank")

            sequence = record.seq
            X = ProteinAnalysis(sequence)

            print(f"Amino Acid Count (A): {X.count_amino_acids()['A']}")
            print(f"Amino Acid Count (E): {X.count_amino_acids()['E']}")
            print(f"Percentage of A: {X.get_amino_acids_percent()['A']:.2f}")
            print(f"Percentage of L: {X.get_amino_acids_percent()['L']:.2f}")
            print(f"Molecular weight: {X.molecular_weight():.2f}")
            print(f"Protein Aromaticity: {X.aromaticity():.2f}")
            print(f"Instability Index: {X.instability_index():.2f}")
            print(f"Isoelectric point: {X.isoelectric_point():.2f}")

            sec_struc = X.secondary_structure_fraction()  # [helix, turn, sheet]
            print(f"Helix content: {sec_struc[0]:.2f}")  # helix

            epsilon_prot = X.molar_extinction_coefficient()  # [reduced, oxidized]
            print(f"Molar Extinction Coefficient (reduced cysteines): {epsilon_prot[0]}")  # with reduced cysteines
            print(f"Molar Extinction Coefficient (oxidized cysteines): {epsilon_prot[1]}")
            print("==============================================\n\n")

        except Exception as e:
            print(
                f"Error: Unable to retrieve or analyze the protein sequence. Please check the protein sequence ID and try again. Details: {e}")

    @staticmethod
    def analyze_protein_from_file():
        """Analyzes protein sequences in a file using detect_sequence_type."""
        try:
            fasta_file = input("Enter your fasta file to analyze protein: ")
            # Using detect_sequence_type to identify sequence types
            sequence_types = SequenceAnalyzer.detect_sequence_type(fasta_file)

            for record in SeqIO.parse(fasta_file, "fasta"):
                seq_type = sequence_types.get(record.id, None)

                if seq_type == "protein":  # Protein Sequence
                    sequence = record.seq
                    X = ProteinAnalysis(sequence)
                    print(f"Analyzing {record.id} (Protein):")
                    print(f"Amino Acid Count (A): {X.count_amino_acids()['A']}")
                    print(f"Amino Acid Count (E): {X.count_amino_acids()['E']}")
                    print(f"Percentage of A: {X.get_amino_acids_percent()['A']:.2f}")
                    print(f"Percentage of L: {X.get_amino_acids_percent()['L']:.2f}")
                    print(f"Molecular weight: {X.molecular_weight():.2f}")
                    print(f"Protein Aromaticity: {X.aromaticity():.2f}")
                    print(f"Instability Index: {X.instability_index():.2f}")
                    print(f"Isoelectric point: {X.isoelectric_point():.2f}")
                    sec_struc = X.secondary_structure_fraction()  # [helix, turn, sheet]
                    print(f"Helix content: {sec_struc[0]:.2f}")  # helix
                    epsilon_prot = X.molar_extinction_coefficient()  # [reduced, oxidized]
                    print(f"Molar Extinction Coefficient (reduced cysteines): {epsilon_prot[0]}")
                    print(f"Molar Extinction Coefficient (oxidized cysteines): {epsilon_prot[1]}")
                else:
                    print(f"{record.id} is not a protein sequence, skipping analysis.")
                print("==============================================\n\n")

        except FileNotFoundError as e:
            print(f"Error: The specified file was not found. Details: {e}")
        except Exception as e:
            print(f"Error: An unexpected error occurred. Details: {e}")


class BlastAnalysisTool:
    @staticmethod
    def multiple_blast( val):
        """Blast for multiple sequences in a file."""

        sequence_types = SequenceAnalyzer.detect_sequence_type(val)

        with open(val) as fasta_file:
            seq_records = list(parse(fasta_file, 'fasta'))

        with open("blast_sequences_output.xml", "w") as file2:
            for record in seq_records:
                seq_id = record.id
                seq_type = sequence_types.get(seq_id, "").lower()

                try:
                    if seq_type in ("dna", "mrna", "rna"):
                        print(f"Running BLASTN on {seq_id}...")
                        result_handle = NCBIWWW.qblast("blastn", "nt", record.seq)
                    elif seq_type == "protein":
                        print(f"Running BLASTP on {seq_id}...")
                        result_handle = NCBIWWW.qblast("blastp", "nr", record.seq)
                    else:
                        print(f"Skipping {seq_id}: Unknown sequence type '{seq_type}'")
                        continue

                    # Write results to file
                    file2.write(result_handle.read())
                    result_handle.close()
                    print(f"BLAST complete for {seq_id}.\n")

                    time.sleep(5)  # Polite delay to avoid overloading NCBI servers

                except Exception as e:
                    print(f"Failed to BLAST {seq_id}: {e}")
                    continue

    from Bio.Blast import NCBIXML

    @staticmethod
    def analyze_blast_output(xml_file="blast_sequences_output.xml", e_value_thresh=1e-5,
                             summary_file="blast_summary.txt"):
        """
        Parses the BLAST XML file and filters hits based on E-value threshold.
        Outputs all results to the console and writes only the top hits to a summary file.
        """
        try:
            with open(xml_file) as result_handle:
                blast_records = NCBIXML.parse(result_handle)

                # Open a file to write the summary of top hits
                with open(summary_file, "w") as summary:
                    summary.write("Query ID, Top Hit Description, E-value, Bit Score, Identity (%) of the top hit of each Query\n\n\n")
                    summary.write("=" * 80 + "\n")

                    for blast_record in blast_records:
                        query_id = blast_record.query
                        print(f"\n=== Results for {query_id} ===")

                        if not blast_record.alignments:
                            print("No hits found.")
                            summary.write(f"{query_id}\nNo hits found\n")
                            continue

                        top_hit_found = False  # To record the top hit for each query in the summary file
                        for alignment in blast_record.alignments:
                            for hsp in alignment.hsps:
                                if hsp.expect < e_value_thresh:
                                    identity_pct = (hsp.identities / hsp.align_length) * 100
                                    print(f"Hit: {alignment.hit_def}")
                                    print(f"  E-value: {hsp.expect:.2e}")
                                    print(f"  Bit score: {hsp.bits:.1f}")
                                    print(f"  Identity: {hsp.identities}/{hsp.align_length} ({identity_pct:.2f}%)")
                                    print("-" * 40)

                                    # Write the top hit to the summary file if not already written
                                    if not top_hit_found:
                                        summary.write(
                                            f"Query id: {query_id}\nTop Hit Description: {alignment.hit_def}\nE-value: {hsp.expect:.2e}\nBit Score: {hsp.bits:.1f}\nIdentity (%): {identity_pct:.2f}\n\n"
                                        )
                                        top_hit_found = True

                            # Continue to the next alignment without breaking the inner loop to show all results in the console

            print(f"\nSummary of top hits saved to {summary_file}")

        except FileNotFoundError:
            print(f"File {xml_file} not found.")
        except Exception as e:
            print(f"Error parsing BLAST results: {e}")




if __name__ == "__main__":
    value = input("Enter your fasta file to determine sequence type: ")
    print(SequenceAnalyzer.detect_sequence_type(value))

    value2= input("Enter your fasta file for Alignment: ")
    output_file=input("Enter name of output text file: ")
    alignment =PairwiseAlignment(value2,output_file)
    alignment.calculate_global_pairwise_similarity_all()

    # Ask if user wants to draw the sequence length histogram
    draw_hist = input("Do you want to draw the sequence length histogram? (y/n): ").lower()
    if draw_hist == 'y':
        alignment.seq_length_histogram()

    #  Ask if user wants to plot GC percentage
    plot_gc = input("Do you want to plot the GC content? (y/n): ").lower()
    if plot_gc == 'y':
        alignment.plot_gc_percentage()

    #  Ask if user wants to generate dot plots
    dot_plot = input("Do you want to generate dot plots for sequence comparisons? (y/n): ").lower()
    if dot_plot == 'y':
        window_size = input("Enter window size for dot plot (default is 7): ").strip()
        window_size = int(window_size) if window_size.isdigit() else 7
        alignment.dot_plot(window=window_size)


    #to retrieve the sequence from genbank
    SequenceRetriever.retrieving_seq()

    #to calculate melting temperatures of nucleotide sequences in a multi fasta file
    AnalyzeNucleotide.melting_temp_for_file()

    # to calculate various properties of protein sequences in a multi fasta file
    ProteinAnalysisTool.analyze_protein_from_file()

    # to calculate melting temperatures of nucleotide sequences when genbank id is given
    AnalyzeNucleotide.melting_temp()

    # to calculate various properties of protein sequences when id is given
    ProteinAnalysisTool.analyze_protein()

    #to carry blast in a multi fasta file
    val = input("Enter your FASTA file to be blasted(can have many sequences): ")
    BlastAnalysisTool.multiple_blast(val)
    BlastAnalysisTool.analyze_blast_output(xml_file="blast_sequences_output.xml", e_value_thresh=1e-5,summary_file="blast_summary.txt")








