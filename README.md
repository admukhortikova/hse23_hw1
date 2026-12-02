# Sequencing quality control and genome assembly

*HSE University bioinformatics coursework.*

This repository documents a short-read assembly workflow using paired-end and mate-pair reads. The original work covers read subsampling, quality control with **FastQC** and **MultiQC**, read trimming, assembly and scaffolding with **Platanus**, and extraction of assembled sequences with **seqtk**.

### Contents

- `scr/hse23_hw1.ipynb` — coursework notebook.
- `data/` — assembled sequence files generated in the coursework, including contigs, scaffolds, gap-closed assemblies and extracted long scaffolds.
- Original commands, figures, and additional Colab links are documented below.

These are course notes and outputs, **not a standalone automated assembly pipeline**. Several commands use paths specific to the original teaching environment and require the corresponding input reads and tools to reproduce.

## Recalculating assembly statistics

The [FASTA metrics script](scripts/assembly_metrics.py) recomputes basic properties of the **five committed assembly FASTA files** using the Python standard library. It measures sequence counts, total bases, longest sequence, N50/L50, GC content (excluding Ns) and unresolved N bases.

The [successful GitHub Actions run](https://github.com/admukhortikova/hse23_hw1/actions/runs/46903338063) recalculated these statistics directly from the checked-in sequences:

| Output file | Sequences | Total bases | N50 (bp) | GC% (excluding Ns) | N bases |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Contigs](data/Poil_contig.fa) | 611 | 3,925,671 | 54,904 | 46.61 | 0 |
| [Scaffolds](data/Poil_scaffold.fa) | 67 | 3,875,528 | 3,834,404 | 46.61 | 6,313 |
| [Gap-closed scaffolds](data/Poil_gapClosed.fa) | 67 | 3,921,741 | 3,880,331 | 46.61 | 1,542 |

The number of unresolved N bases fell from **6,313** in the scaffold output to **1,542** after gap closing. This reports an observed change in the stored FASTA files, not independent verification of assembly accuracy or read-level improvements. Total lengths also change between stages.

The two separately saved longest-scaffold FASTA files are evaluated in the [full JSON results](reports/assembly_metrics.json), but omitted from the table because single-record N50 is simply that record's length.


```bash
python -m unittest discover -s tests -v
python scripts/assembly_metrics.py --output reports/assembly_metrics.json
```

[GitHub Actions](.github/workflows/assembly-metrics.yml) runs the same tests and calculation and publishes a [machine-readable summary](reports/assembly_metrics.json) after a successful run. The summary distinguishes contigs, scaffold files and single extracted scaffolds.

**Methodological scope:** These are derived statistics from FASTA outputs already committed to this repository. They do **not** reproduce read subsampling, QC, Platanus assembly, scaffolding or gap closing; the original raw reads and software environment are not packaged here. In particular, N50 of an extracted single longest scaffold is not a meaningful whole-assembly continuity metric.

## Original coursework notes (Russian)

# hse23_hw1
**1. Создание ссылок в папке**  
ls /usr/share/data-minor-bioinf/assembly/* | xargs -tI{} ln -s {}  
**2. Выбор случайныйх чтений**    
SEED=727  
seqtk sample -s$SEED oil_R1.fastq 5000000 > R1_PE.fastq  
seqtk sample -s$SEED oil_R2.fastq 5000000 > R2_PE.fastq  
seqtk sample -s$SEED oilMP_S4_L001_R1_001.fastq 1500000 > R1_MP.fastq   
seqtk sample -s$SEED oilMP_S4_L001_R2_001.fastq 1500000 > R2_MP.fastq  
**3. Оценка чтений используя FastQC**    
mkdir fastqc  
ls *.fastq | xargs -P 4 -tI{} fastqc -o fastqc {}   
**4. Создание отчета через MultiQC**     
mkdir multiqc  
multiqc -o multiqc fastqc  
**5. Обрезание чтений**  
platanus_trim R1_PE.fastq R2_PE.fastq  
platanus_internal_trim R1_MP.fastq R2_MP.fastq  
**6. Удаление изначальных файлов**  
rm *.fastq  
**7. Оценка качества обрезанных чтений используя FastQC**  
mkdir trimmed_fastqc   
ls trimmed_fastq/* | xargs -P 4 -tI{} fastqc -o trimmed_fastqc {}  
**8. Создание отчета для обрезанных чтений через MultiQC**  
mkdir trimmed_multiqc 
multiqc -o trimmed_multiqc trimmed_fastqc  
**9. Сбор контиг**  
time platanus assemble -o Poil -f trimmed_fastq/R1_PE.fastq.trimmed trimmed_fastq/R2_PE.fastq.trimmed 2> assemble.log &    
**10. Сбор скаффолдов**      
1)time platanus scaffold -o Poil -c Poil_contig.fa -IP1 trimmed_fastq/R1_PE.fastq.trimmed trimmed_fastq/R2_PE.fastq.trimmed -OP2 trimmed_fastq/R1_MP.fastq.int_trimmed trimmed_fastq/R2_MP.fastq.int_trimmed 2> scaffold.log &   
2)echo scaffold1_len3834389_cov231 > scaffold_name.txt    
3)seqtk subseq Poil_scaffold.fa scaffold_name.txt > longest_scaffold.fna  
**11. Gap_close**    
1)time platanus gap_close -o Poil -c Poil_scaffold.fa -IP1 trimmed_fastq/R1_PE.fastq.trimmed  trimmed_fastq/R2_PE.fastq.trimmed -OP2 trimmed_fastq/R1_MP.fastq.int_trimmed trimmed_fastq/R2_MP.fastq.int_trimmed 2> gapclose.log &   
2)echo scaffold1_cov231 > longest_scaffold_gapclosed.txt    
3)seqtk subseq Poil_gapClosed.fa longest_scaffold_gapclosed.txt > longest_scaffold_gapclosed.fna  
**12. Не trimmed**    
![image1](https://github.com/admukhortikova/hse23_hw1/assets/146677685/a14de087-1e85-4982-9e97-927abea25165)  
![image2](https://github.com/admukhortikova/hse23_hw1/assets/146677685/b121ab7d-fef0-44ee-ae26-bc6e1486d069)
![image3](https://github.com/admukhortikova/hse23_hw1/assets/146677685/3bf1c9d6-64ee-4143-a8b9-31bdff71dd07)
![image4](https://github.com/admukhortikova/hse23_hw1/assets/146677685/9dc1fe62-ae50-4bc8-b3aa-5dc1900fedb9)
![image5](https://github.com/admukhortikova/hse23_hw1/assets/146677685/09ff1666-b04c-4a96-bb78-d7135e77b78b)  
**13. Trimmed**  
![image6](https://github.com/admukhortikova/hse23_hw1/assets/146677685/bf228439-ca03-4c81-8019-770ad60fae10)  
![image7](https://github.com/admukhortikova/hse23_hw1/assets/146677685/3fa2c88f-368d-4e66-a836-c1ae237f0c06)  
![image8](https://github.com/admukhortikova/hse23_hw1/assets/146677685/1b8e585b-2180-45d4-aa53-89ae66e2c718)  
**14. Ссылка на коллаб**  
https://colab.research.google.com/drive/1hIsPEP_47Y25W-5LBR9-rXT0MCuDxwCx?authuser=0#scrollTo=hgwHyVfc-NZV  
**15. Бонусная часть**  
1) Команды те же самые, только взяла 500 тысяч чтений типа paired-end и 150 тысяч чтений типа mate-pairs  
2) Коллаб бонусной части:  
https://colab.research.google.com/drive/1F-IQGnX9Wq6fzFO3FF1_jbwS01yL1eP_?usp=sharing
   

