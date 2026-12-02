# alnqc

Alignment QC from fragment placements on transcripts: read origin, biotypes, gene body coverage and TIN

## Installation

Install Morloc, build an environment if you do not have one, then enter a
shell in it and install this module and its Rust implementation:

```sh
curl -fsSL https://morloc.io/install.sh | sh
mim new      # build the environment
mim shell    # enter the environment
morloc install morloc-bio/alnqc
morloc install morloc-bio/alnqc-rust
```

Details on Morloc and its installation are in the
[documentation](https://morloc-project.github.io/docs/).

## Examples

Import alnqc with its Rust implementation, build a tool from it, and write six reads, two genes and the reads' placements:

```sh
cat > tools.loc << 'EOF'
module tools (refs, qc)

import root
import bio/bio
import bio/convert
import bio/convert-rust
import bio/alnqc
import bio/alnqc-rust

--' Annotate mapper references with their genes and biotypes
refs ::
  --' Reference names
  [Str] ->
  --' Reference lengths
  [Int] ->
  [GeneInfo] ->
  AlnQcRefs
refs names lens genes = alnQcRefs names lens genes

--' Alignment QC of single-end reads and their placements
--' @render -o/--origin=origin
--' @render -b/--biotypes=biotypeCountsText($1)
--' @with -t/--tin=tin
qc ::
  AlnQcRefs ->
  --' Reads, as FASTQ
  --' @check.path r
  Str ->
  --' Placements of each read
  [FragHits] ->
  <IO> AlnQc
qc r fq fs = do
  reads <- collectSource (readFastq fq)
  alnQcReads r reads fs

--' Percent of reads by where they were placed
origin :: AlnQc -> Str
origin q = readOriginText "reads" q

--' Transcript integrity (TIN) of each covered transcript
tin :: AlnQc -> [(Int, Real)]
tin q = tinValues 1 q
EOF
morloc make -o tools tools.loc

s=ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC
printf "@r%d\n$s\n+\n${s//?/I}\n" 0 1 2 3 4 5 > reads.fq
printf '[{"id":"g0","name":"G0","biotype":"protein_coding","txs":["t0","t1"]},%s]\n' \
  '{"id":"g1","name":"G1","biotype":"rRNA","txs":["t2"]}' > genes.json
hit() { printf '{"tx":%d,"pos":%d,"fwd":true,"fragLen":0,"mates":0,"score":50,"weight":1,"format":-1}' "$1" "$2"; }
# unmapped, decoy, on t0, on t0, on t0 and t1 (one gene), on t0 and t2 (two genes)
printf '[{"hits":[],"decoy":false},{"hits":[],"decoy":true}%s]\n' "$(printf ',{"hits":[%s],"decoy":false}' \
  "$(hit 0 0)" "$(hit 0 100)" "$(hit 0 0),$(hit 1 0)" "$(hit 0 0),$(hit 2 0)")" > frags.json
```

Annotate the mapper's references with their genes and biotypes, and keep them for the QC:

```sh
./tools refs '["t0","t1","t2","chr1"]' '[200,200,100,5000]' genes.json | tee refs.json
{"lengths":[200,200,100,5000],"genes":[0,0,1,-1],"geneIds":["g0","g1"],"biotypes":[0,0,1,-1],"biotypeNames":["protein_coding","rRNA"]}
```

Report the percent of reads by where they were placed:

```sh
./tools qc refs.json reads.fq frags.json --origin | tail -n 2
Sample	One transcript	One gene	Several genes	Decoy (genomic)	Unmapped
reads	33.333333333333336	16.666666666666668	16.666666666666668	16.666666666666668	16.666666666666668
```

Count reads by biotype, splitting a read placed on several genes:

```sh
./tools qc refs.json reads.fq frags.json --biotypes | tail -n 2
protein_coding	3.5
rRNA	0.5
```

Compute the transcript integrity number (TIN) of each covered transcript:

```sh
./tools qc refs.json reads.fq frags.json --tin
[[0,47.247039371057525],[1,24.99999999999994]]
```
