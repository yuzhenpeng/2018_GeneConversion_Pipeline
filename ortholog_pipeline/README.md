# Vertebrate Ortholog CDS/Protein Extraction Pipeline

该流程用于在仅有目标物种基因组序列和多参考物种蛋白序列时，自动鉴定候选直系同源基因，输出CDS与蛋白序列，并完成质量控制。

## 功能

- 使用 `miniprot` 将参考蛋白映射到目标物种基因组，提取候选编码区。
- 使用 `DIAMOND` 执行 reciprocal best hit (RBH) 过滤，尽量排除旁系同源干扰。
- 质量控制（QC）包含：
  - CDS长度是否为3的倍数（六联码阅读框保持）
  - 是否含起始密码子（ATG）
  - 是否含终止密码子（TAA/TAG/TGA）
  - 是否存在提前终止（内部 `*`）
  - 是否有 `miniprot` 标注的潜在移码信息
- 输出：
  - 结果统计表
  - 单物种正交基因CDS/蛋白FASTA
  - 多物种同一基因的CDS/蛋白FASTA

## 依赖

- Python 3.8+
- [miniprot](https://github.com/lh3/miniprot)
- [DIAMOND](https://github.com/bbuchfink/diamond)

## 输入文件

1. 合并后的参考蛋白FASTA（建议ID标准化为统一基因ID）：
   - 例如 `references/combined_reference.pep.fa`
2. 目标基因组清单（TSV，两列）
   - `species<TAB>path/to/genome.fa`

示例见 `examples/input/`。

## 运行示例

```bash
python ortholog_pipeline.py \
  --reference-proteins examples/input/reference_proteins.fa \
  --genome-manifest examples/input/genome_manifest.tsv \
  --outdir results_demo \
  --threads 16
```

## 输出结构

```text
results_demo/
  ortholog_summary.tsv
  multispecies_by_gene/
    GENE1.cds.fa
    GENE1.pep.fa
  speciesA/
    speciesA.miniprot.gff3
    speciesA.orthologs.cds.fa
    speciesA.orthologs.pep.fa
    ...
```

- `ortholog_summary.tsv`：每个物种每个基因的候选状态与QC标记。
- `*.orthologs.cds.fa` / `*.orthologs.pep.fa`：某一物种通过RBH且QC通过的结果。
- `multispecies_by_gene/*.cds.fa` / `*.pep.fa`：同一基因在多个物种中的序列集合。

## 输出文件示例

见 `examples/output/`：

- `ortholog_summary.example.tsv`
- `speciesX.orthologs.cds.example.fa`
- `speciesX.orthologs.pep.example.fa`
- `GENE1.multispecies.cds.example.fa`
- `GENE1.multispecies.pep.example.fa`

## 注意事项

1. RBH可以显著减少旁系同源，但对于复杂基因家族仍建议后续结合系统发育树复核。
2. 如果目标基因组装较碎，可能出现片段化CDS；该流程会通过QC标记识别不完整或异常编码区。
3. 默认使用标准遗传密码表（核基因）。
