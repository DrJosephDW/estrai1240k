"""Estrae i genotipi del pannello 1240k da un file CRAM (hg19/GRCh37 o hg38)."""
import gzip
import os
import queue
import shutil
import subprocess
import sys
import tempfile
import threading
import tkinter as tk
import urllib.request
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

UCSC = "https://hgdownload.soe.ucsc.edu/goldenPath"
CHR1 = {249250621: "hg19", 248956422: "hg38"}
CHROMS = [str(i) for i in range(1, 23)] + ["X", "Y"]
SNP_CODES = {"23": "X", "24": "Y"}
COMP = str.maketrans("ACGT", "TGCA")
MIN_DP = 3  # sotto questa profondità il genotipo è considerato mancante
CACHE = Path(os.environ.get("LOCALAPPDATA", Path.home())) / "Estrai1240k"
NOWIN = getattr(subprocess, "CREATE_NO_WINDOW", 0)


def tool(name):
    base = Path(getattr(sys, "_MEIPASS", Path(__file__).parent))
    local = base / "bin" / (name + ".exe")
    found = str(local) if local.exists() else shutil.which(name)
    if not found:
        raise RuntimeError(f"Programma mancante: {name}")
    return found


def run(args):
    r = subprocess.run(args, capture_output=True, text=True, errors="replace",
                       creationflags=NOWIN)
    if r.returncode:
        raise RuntimeError(r.stderr[-1500:])
    return r.stdout


def download(url, dest, log):
    if dest.exists():
        return dest
    log(f"Scarico {dest.name} (solo la prima volta, può richiedere tempo)...")
    part = dest.with_name(dest.name + ".part")
    urllib.request.urlretrieve(url, part)
    part.replace(dest)
    return dest


def read_header(cram):
    lengths = {}
    for line in run([tool("htsfile"), "-h", cram]).splitlines():
        if line.startswith("@SQ"):
            f = dict(x.split(":", 1) for x in line.split("\t")[1:])
            lengths[f["SN"]] = int(f["LN"])
    pref = "chr" if "chr1" in lengths else ""
    build = CHR1.get(lengths.get(pref + "1"))
    if not build:
        raise RuntimeError("Genoma di riferimento non riconosciuto (né hg19 né hg38).")
    return build, pref, set(lengths)


def get_reference(build, pref, log):
    """FASTA con i soli cromosomi 1-22, X, Y, nominati come nel CRAM."""
    fasta = CACHE / f"{build}_{pref or 'nochr'}.fa"
    if fasta.exists():
        return fasta
    gz = download(f"{UCSC}/{build}/bigZips/{build}.fa.gz", CACHE / f"{build}.fa.gz", log)
    log("Preparo il genoma di riferimento...")
    wanted = {"chr" + c: pref + c for c in CHROMS}
    part = fasta.with_name(fasta.name + ".part")
    keep = False
    with gzip.open(gz, "rt") as src, open(part, "w", newline="\n") as out:
        for line in src:
            if line.startswith(">"):
                name = line[1:].split()[0]
                keep = name in wanted
                if keep:
                    out.write(f">{wanted[name]}\n")
            elif keep:
                out.write(line)
    part.replace(fasta)
    return fasta


def read_fasta(path):
    name, chunks = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name:
                    yield name, "".join(chunks)
                name, chunks = line[1:].strip(), []
            else:
                chunks.append(line.strip())
    if name:
        yield name, "".join(chunks)


def read_snps(path):
    snps = []
    with open(path) as f:
        for line in f:
            x = line.split()
            if not x:
                continue
            if len(x) < 6:
                raise RuntimeError("Il file .snp deve avere 6 colonne.")
            snps.append((x[0], SNP_CODES.get(x[1], x[1]), x[2], int(x[3]),
                         x[4].upper(), x[5].upper()))
    return snps


def map_positions(snps, build, pref, log):
    """Per ogni SNP: (cromosoma, posizione, filamento_invertito) oppure None."""
    lift = None
    if build == "hg38":
        from pyliftover import LiftOver
        chain = download(f"{UCSC}/hg19/liftOver/hg19ToHg38.over.chain.gz",
                         CACHE / "hg19ToHg38.over.chain.gz", log)
        log("Converto le posizioni da hg19 a hg38...")
        lift = LiftOver(str(chain))
    result = []
    for _, chrom, _, pos, _, _ in snps:
        item = None
        if chrom in CHROMS:
            if lift is None:
                item = (pref + chrom, pos, False)
            else:
                hit = lift.convert_coordinate("chr" + chrom, pos - 1)
                if hit and hit[0][0] == "chr" + chrom:
                    item = (pref + chrom, hit[0][1] + 1, hit[0][2] == "-")
        result.append(item)
    return result


def extract(cram, snp_file, log):
    CACHE.mkdir(parents=True, exist_ok=True)
    if not (Path(cram + ".crai").exists() or Path(cram).with_suffix(".crai").exists()):
        raise RuntimeError("Manca l'indice .crai: deve stare nella stessa cartella del .cram.")

    build, pref, contigs = read_header(cram)
    log(f"Il CRAM è allineato su {build}.")
    snps = read_snps(snp_file)
    mapped = map_positions(snps, build, pref, log)
    fasta = get_reference(build, pref, log)

    wanted = {}
    for i, m in enumerate(mapped):
        if m:
            wanted.setdefault(m[0], []).append(i)

    letters = ["--"] * len(snps)

    with tempfile.TemporaryDirectory() as tmp:
        for chrom, seq in read_fasta(fasta):
            if chrom not in wanted or chrom not in contigs:
                continue
            log(f"Cromosoma {chrom}...")
            sites = {}
            for i in wanted[chrom]:
                _, pos, flip = mapped[i]
                a1, a2 = snps[i][4], snps[i][5]
                if flip:
                    a1, a2 = a1.translate(COMP), a2.translate(COMP)
                ref = seq[pos - 1:pos].upper()
                if ref in (a1, a2):
                    sites[pos] = (i, a1, a2, ref, a2 if ref == a1 else a1)
            if not sites:
                continue

            tsv = Path(tmp) / "sites.tsv"
            with open(tsv, "w", newline="\n") as f:
                for pos in sorted(sites):
                    _, _, _, ref, alt = sites[pos]
                    f.write(f"{chrom}\t{pos}\t{ref},{alt}\n")
            run([tool("bgzip"), "-f", str(tsv)])
            tsv_gz = str(tsv) + ".gz"
            run([tool("tabix"), "-f", "-s1", "-b2", "-e2", tsv_gz])

            bcf = tool("bcftools")
            cmds = [
                [bcf, "mpileup", "-f", str(fasta), "-r", chrom, "-T", tsv_gz,
                 "-q", "30", "-Q", "20", "-a", "FORMAT/DP", "-Ou", cram],
                [bcf, "call", "-m", "-C", "alleles", "-T", tsv_gz, "-Ou"],
                [bcf, "query", "-f", "%POS[\t%TGT\t%DP]\n"],
            ]
            procs, errors = [], []
            prev = None
            for n, cmd in enumerate(cmds):
                err = open(Path(tmp) / f"err{n}.txt", "w+")
                errors.append(err)
                p = subprocess.Popen(cmd, stdin=prev, stdout=subprocess.PIPE,
                                     stderr=err, creationflags=NOWIN)
                if prev:
                    prev.close()
                prev = p.stdout
                procs.append(p)

            for raw in prev:
                fields = raw.decode().rstrip().split("\t")
                if len(fields) < 3 or int(fields[0]) not in sites:
                    continue
                i, a1, a2, _, _ = sites[int(fields[0])]
                gt = fields[1].replace("|", "/").split("/")
                dp = int(fields[2]) if fields[2].isdigit() else 0
                if dp < MIN_DP or len(gt) != 2 or any(g not in (a1, a2) for g in gt):
                    continue
                pair = "".join(gt)
                letters[i] = pair.translate(COMP) if mapped[i][2] else pair

            failed = [p.wait() for p in procs]
            message = ""
            for err in errors:
                err.seek(0)
                message += err.read()[-700:]
                err.close()
            if any(failed):
                raise RuntimeError(message)

    sex_sites = [i for i, s in enumerate(snps) if s[1] == "Y"]
    male = bool(sex_sites) and sum(
        letters[i] != "--" for i in sex_sites) > 0.3 * len(sex_sites)

    rows = []
    for s, g in zip(snps, letters):
        rsid, chrom, pos = s[0], s[1], s[3]
        if g == "--" or (chrom == "Y" and not male):
            continue
        # nei maschi X (fuori dalle regioni PAR) e Y hanno una sola lettera
        par = chrom == "X" and (60001 <= pos <= 2699520
                                or 154931044 <= pos <= 155260560)
        if male and chrom in ("X", "Y") and not par:
            if g[0] != g[1]:
                continue
            g = g[0]
        else:
            g = "".join(sorted(g))
        rows.append((CHROMS.index(chrom), pos, rsid, chrom, g))
    if not rows:
        raise RuntimeError("Nessun genotipo estratto: controlla i file.")

    out = Path(cram).with_name(Path(cram).stem + "_23andMe.txt")
    with open(out, "w", newline="\r\n") as f:
        f.write("# File in formato 23andMe, posizioni GRCh37/hg19, filamento +\n")
        f.write("# rsid\tchromosome\tposition\tgenotype\n")
        for _, pos, rsid, chrom, g in sorted(rows):
            f.write(f"{rsid}\t{chrom}\t{pos}\t{g}\n")
    log(f"Finito: {len(rows):,} SNP su {len(snps):,}. File salvato: {out}")


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("Estrai 1240k da CRAM")
        self.resizable(False, False)
        self.messages = queue.Queue()
        self.cram = tk.StringVar()
        self.snp = tk.StringVar()
        self.row(0, "File .cram", self.cram, "*.cram")
        self.row(1, "File .snp", self.snp, "*.snp")
        self.button = ttk.Button(self, text="Estrai", command=self.start)
        self.button.grid(row=2, column=1, pady=6)
        self.bar = ttk.Progressbar(self, mode="indeterminate")
        self.bar.grid(row=3, column=0, columnspan=3, sticky="ew", padx=8)
        self.box = tk.Text(self, width=80, height=12, state="disabled")
        self.box.grid(row=4, column=0, columnspan=3, padx=8, pady=8)
        self.after(200, self.poll)

    def row(self, n, label, var, pattern):
        ttk.Label(self, text=label).grid(row=n, column=0, padx=8, pady=4, sticky="w")
        ttk.Entry(self, textvariable=var, width=65).grid(row=n, column=1)

        def browse():
            path = filedialog.askopenfilename(filetypes=[(pattern, pattern)])
            if path:
                var.set(path)

        ttk.Button(self, text="Sfoglia", command=browse).grid(row=n, column=2, padx=8)

    def start(self):
        cram, snp = self.cram.get(), self.snp.get()
        if not (os.path.isfile(cram) and os.path.isfile(snp)):
            messagebox.showerror("Errore", "Seleziona il file .cram e il file .snp.")
            return
        self.button.config(state="disabled")
        self.bar.start()

        def work():
            try:
                extract(cram, snp, lambda m: self.messages.put(("log", m)))
                self.messages.put(("end", "Estrazione completata."))
            except Exception as e:
                self.messages.put(("error", str(e)))

        threading.Thread(target=work, daemon=True).start()

    def poll(self):
        while not self.messages.empty():
            kind, text = self.messages.get()
            self.box.config(state="normal")
            self.box.insert("end", text + "\n")
            self.box.see("end")
            self.box.config(state="disabled")
            if kind != "log":
                self.bar.stop()
                self.button.config(state="normal")
                show = messagebox.showinfo if kind == "end" else messagebox.showerror
                show("Estrai 1240k", text)
        self.after(200, self.poll)


if __name__ == "__main__":
    App().mainloop()
