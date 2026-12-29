import tkinter as tk
from tkinter import filedialog, messagebox
from Bio import SeqIO, pairwise2
import matplotlib.pyplot as plt
from Bio.SeqUtils import gc_fraction
from Bio.SeqUtils import MeltingTemp as mt
from Bio import Entrez
import time
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
import os


from sequence_aligner_refined import SequenceAnalyzer, PairwiseAlignment

# Import your SequenceAnalyzer and PairwiseAlignment classes here.

Entrez.email = "chashali@gmail.com"  # Your email for Entrez access


class SequenceAnalyzerGUI(tk.Tk):
    def __init__(self):
        super().__init__()

        self.title("Sequence Analyzer")
        self.geometry("800x600")

        self.fasta_file = ""


        # Add UI elements
        self.create_widgets()

    def create_widgets(self):
        # File selection for FASTA file
        self.fasta_file_label = tk.Label(self, text="Select FASTA File")
        self.fasta_file_label.grid(row=0, column=0, padx=10, pady=10)

        self.fasta_file_button = tk.Button(self, text="Browse", command=self.select_fasta_file)
        self.fasta_file_button.grid(row=0, column=1, padx=10, pady=10)


        # Buttons for actions
        self.detect_type_button = tk.Button(self, text="Detect Sequence Type", command=self.detect_sequence_type)
        self.detect_type_button.grid(row=2, column=0, columnspan=2, pady=10)



        # Output display area (Text widget)
        self.output_text = tk.Text(self, height=15, width=70)
        self.output_text.grid(row=7, column=0, columnspan=2, padx=10, pady=10)

        # Scrollbar for output_text
        self.scrollbar = tk.Scrollbar(self, command=self.output_text.yview)
        self.scrollbar.grid(row=7, column=2, sticky="ns")
        self.output_text.config(yscrollcommand=self.scrollbar.set)

        # Button to open AlignmentGUI
        self.open_alignment_button = tk.Button(self, text="Open Alignment GUI", command=self.open_alignment_gui)
        self.open_alignment_button.grid(row=3, column=0, columnspan=2, pady=10)

    def select_fasta_file(self):
        self.fasta_file = filedialog.askopenfilename(title="Select a FASTA file",
                                                     filetypes=[("FASTA files", "*.fasta")])
        if self.fasta_file:
            self.output_text.insert(tk.END, f"FASTA file selected: {self.fasta_file}\n")

    def detect_sequence_type(self):
        if not self.fasta_file:
            messagebox.showerror("Error", "Please select a FASTA file first.")
            return

        sequence_types = SequenceAnalyzer.detect_sequence_type(self.fasta_file)
        if sequence_types:
            self.output_text.insert(tk.END, f"Sequence Types: {sequence_types}\n")

    def open_alignment_gui(self):
        # Create and open the AlignmentGUI window
        alignment_gui = AlignmentGUI()
        alignment_gui.mainloop()

class AlignmentGUI(tk.Tk):
    def __init__(self):
        super().__init__()

        self.title("Sequence Aligner")
        self.geometry("800x600")

        self.fasta_file = ""
        self.output_file = ""

        # Add UI elements
        self.create_widgets()

    def create_widgets(self):
        # File selection for FASTA file
        self.fasta_file_label = tk.Label(self, text="Select FASTA File")
        self.fasta_file_label.grid(row=0, column=0, padx=10, pady=10)

        self.fasta_file_button = tk.Button(self, text="Browse", command=self.select_fasta_file)
        self.fasta_file_button.grid(row=0, column=1, padx=10, pady=10)

        # Output file selection
        self.output_file_label = tk.Label(self, text="Output File Name")
        self.output_file_label.grid(row=1, column=0, padx=10, pady=10)

        self.output_file_entry = tk.Entry(self, width=20)
        self.output_file_entry.grid(row=1, column=1, padx=10, pady=10)

        self.align_button = tk.Button(self, text="Calculate Alignment", command=self.calculate_alignment)
        self.align_button.grid(row=3, column=0, columnspan=2, pady=10)

        self.hist_button = tk.Button(self, text="Plot Sequence Length Histogram", command=self.plot_histogram)
        self.hist_button.grid(row=4, column=0, columnspan=2, pady=10)

        self.gc_button = tk.Button(self, text="Plot GC Content", command=self.plot_gc_content)
        self.gc_button.grid(row=5, column=0, columnspan=2, pady=10)

        self.dot_plot_button = tk.Button(self, text="Generate Dot Plots", command=self.generate_dot_plots)
        self.dot_plot_button.grid(row=6, column=0, columnspan=2, pady=10)

        # Frame to display matplotlib plots
        self.plot_frame = tk.Frame(self)
        self.plot_frame.grid(row=8, column=0, columnspan=3, pady=10)

        # Output display area (Text widget)
        self.output_text = tk.Text(self, height=15, width=70)
        self.output_text.grid(row=7, column=0, columnspan=2, padx=10, pady=10)

        # Scrollbar for output_text
        self.scrollbar = tk.Scrollbar(self, command=self.output_text.yview)
        self.scrollbar.grid(row=7, column=2, sticky="ns")
        self.output_text.config(yscrollcommand=self.scrollbar.set)

    def select_fasta_file(self):
        self.fasta_file = filedialog.askopenfilename(title="Select a FASTA file",
                                                     filetypes=[("FASTA files", "*.fasta")])
        if self.fasta_file:
            self.output_text.insert(tk.END, f"FASTA file selected: {self.fasta_file}\n")

    def calculate_alignment(self):
        if not self.fasta_file or not self.output_file_entry.get():
            messagebox.showerror("Error", "Please select a FASTA file and provide an output file name.")
            return

        self.output_file = self.output_file_entry.get()
        alignment = PairwiseAlignment(self.fasta_file, self.output_file)
        alignment.calculate_global_pairwise_similarity_all()

        self.output_text.insert(tk.END, f"Pairwise Alignment results saved to {self.output_file}\n")



    def plot_histogram(self):
        if not self.fasta_file:
            messagebox.showerror("Error", "Please select a FASTA file first.")
            return

        # Ensure output directory exists
        output_dir = "saved_histograms"
        os.makedirs(output_dir, exist_ok=True)

        # Clear previous plots in the frame
        for widget in self.plot_frame.winfo_children():
            widget.destroy()

        alignment = PairwiseAlignment(self.fasta_file, self.output_file)

        # Monkey-patch plt.show to prevent popup
        original_show = plt.show
        plt.show = lambda: None

        # Capture created figures
        original_figure = plt.figure
        figs = []

        def custom_figure(*args, **kwargs):
            fig = original_figure(*args, **kwargs)
            figs.append(fig)
            return fig

        plt.figure = custom_figure

        alignment.seq_length_histogram()

        # Restore original functions
        plt.show = original_show
        plt.figure = original_figure

        # Save each figure
        for i, fig in enumerate(figs):
            save_path = os.path.join(output_dir, f"histogram_{i + 1}.png")
            fig.savefig(save_path)
            plt.close(fig)

        self.output_text.insert(tk.END, f"{len(figs)} histogram(s) saved in '{output_dir}' folder.\n")

    def plot_gc_content(self):
        if not self.fasta_file:
            messagebox.showerror("Error", "Please select a FASTA file first.")
            return

        alignment = PairwiseAlignment(self.fasta_file, self.output_file)
        alignment.plot_gc_percentage()
        self.output_text.insert(tk.END, "GC content plot generated.\n")

    def generate_dot_plots(self):
        if not self.fasta_file:
            messagebox.showerror("Error", "Please select a FASTA file first.")
            return

        alignment = PairwiseAlignment(self.fasta_file, self.output_file)
        alignment.dot_plot()
        self.output_text.insert(tk.END, "Dot plot generated.\n")


if __name__ == "__main__":
    app = SequenceAnalyzerGUI()

    app.mainloop()

