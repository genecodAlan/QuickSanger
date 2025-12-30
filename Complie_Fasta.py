import tkinter as tk
from tkinter import filedialog, messagebox
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

def select_files():
    # Open file dialog to select multiple FASTA files
    file_paths = filedialog.askopenfilenames(title="Select FASTA files", filetypes=[("FASTA files", "*.fasta *.fa *.fna *.ffn *.faa *.frn")])
    return list(file_paths)

def save_file():
    # Ask user where to save the output file
    return filedialog.asksaveasfilename(defaultextension=".fasta", filetypes=[("FASTA files", "*.fasta *.fa")])

def merge_and_deduplicate(fasta_files, output_file):
    seen_seqs = set()
    unique_records = []

    for file in fasta_files:
        for record in SeqIO.parse(file, "fasta"):
            seq_str = str(record.seq)
            if seq_str not in seen_seqs:
                seen_seqs.add(seq_str)
                unique_records.append(record)

    SeqIO.write(unique_records, output_file, "fasta")
    return len(unique_records)

def main():
    root = tk.Tk()
    root.withdraw()  # Hide main window

    fasta_files = select_files()
    if not fasta_files:
        messagebox.showinfo("No files", "No FASTA files selected.")
        return

    output_file = save_file()
    if not output_file:
        messagebox.showinfo("Cancelled", "No output file specified.")
        return

    count = merge_and_deduplicate(fasta_files, output_file)
    messagebox.showinfo("Done", f"Combined {len(fasta_files)} file(s) into {output_file}\n{count} unique sequences written.")

if __name__ == "__main__":
    main()
