# Protein 3D Structure Landing Plan: AlphaFold DB + ESMFold

目标：为 `ph`、`topt`、`kcat_km` 三个任务生成可追踪的 PDB 文件，并输出结构质量索引。

## 路线

```text
ph / topt 有 UniProtID
→ 先查 AlphaFold DB API
→ 下载官方 PDB

kcat_km 没有 UniProtID
→ 用 sequence 去重
→ ESMFold 本地预测 PDB

AlphaFold DB 失败样本
→ 可用 ESMFold fallback
```

这样避免全量本地 MSA/ColabFold，先用官方已发布结构补齐大头，再用 ESMFold 覆盖无 UniProtID 样本。

## 目录

```text
data/protein3d/
├── protein_master.csv
├── protein3d_index.csv
└── pdb/
    ├── alphafold_db/
    └── esmfold/
```

## 1. 构建唯一蛋白索引

```bash
cd code_GNN

python scripts/build_protein_master.py \
  --project_root . \
  --output data/protein3d/protein_master.csv
```

输出字段：

- `protein_id`: UniProtID 或 sequence SHA1。
- `protein_key`: `uniprot:{id}` 或 `seq:{sha1}`。
- `structure_source`: `alphafold_db` 或 `esmfold`。
- `pdb_path`: 下载/预测完成后写入。
- `status`: 当前状态。

成功标准：

```bash
python scripts/build_protein_master.py --project_root .
```

命令能打印唯一蛋白数，并生成 `data/protein3d/protein_master.csv`。

## 2. 下载 AlphaFold DB PDB

```bash
python scripts/download_alphafold_db.py \
  --project_root . \
  --master_csv data/protein3d/protein_master.csv \
  --out_dir data/protein3d/pdb/alphafold_db
```

小规模 smoke test：

```bash
python scripts/download_alphafold_db.py \
  --project_root . \
  --limit 5
```

成功标准：

- `data/protein3d/pdb/alphafold_db/*.pdb` 有文件。
- `protein_master.csv` 中对应行 `status=downloaded`。
- 失败样本标为 `afdb_failed`，后续可 fallback。

## 3. 用 ESMFold 预测无 UniProtID 样本

ESMFold 建议单独环境，避免和当前训练环境冲突。

```bash
conda create -n esmfold python=3.9 -y
conda activate esmfold

pip install torch
pip install "fair-esm[esmfold]"
pip install 'dllogger @ git+https://github.com/NVIDIA/dllogger.git'
pip install 'openfold @ git+https://github.com/aqlaboratory/openfold.git@4b41059694619831a7db195b7e0988fc4ff3a307'
```

运行：

```bash
python scripts/run_esmfold_batch.py \
  --project_root . \
  --master_csv data/protein3d/protein_master.csv \
  --out_dir data/protein3d/pdb/esmfold \
  --device cuda \
  --chunk_size 128
```

小规模 smoke test：

```bash
python scripts/run_esmfold_batch.py \
  --project_root . \
  --limit 3 \
  --device cuda
```

AlphaFold DB 失败样本 fallback：

```bash
python scripts/run_esmfold_batch.py \
  --project_root . \
  --include_afdb_failed \
  --device cuda
```

如果显存不足，把 `--chunk_size` 降到 `64` 或 `32`。

## 4. 验证 PDB 覆盖率和 pLDDT

```bash
python scripts/validate_pdb_coverage.py \
  --project_root . \
  --master_csv data/protein3d/protein_master.csv \
  --output data/protein3d/protein3d_index.csv \
  --min_coverage 0.8
```

输出字段：

- `num_ca`: PDB 中 CA 原子数量。
- `coverage`: `num_ca / len(sequence)`。
- `mean_plddt`: PDB B-factor 列均值。AlphaFold DB 和 ESMFold 都把 pLDDT 写在 B-factor 位置。
- `structure_status`: `structure_ok`、`low_coverage`、`missing_pdb`、`invalid_pdb`。

成功标准：

- `structure_ok` 覆盖绝大多数样本。
- `missing_pdb` 只剩下载/预测失败样本。
- `low_coverage` 和 `invalid_pdb` 后续单独排查。

## 5. 推荐执行顺序

```bash
cd code_GNN

python scripts/build_protein_master.py --project_root .

python scripts/download_alphafold_db.py --project_root .

python scripts/run_esmfold_batch.py \
  --project_root . \
  --device cuda \
  --chunk_size 128

python scripts/run_esmfold_batch.py \
  --project_root . \
  --include_afdb_failed \
  --device cuda \
  --chunk_size 128

python scripts/validate_pdb_coverage.py --project_root .
```

## 真实参考

- AlphaFold 官方代码: <https://github.com/google-deepmind/alphafold>
- AlphaFold DB 说明: <https://github.com/google-deepmind/alphafold/blob/main/afdb/README.md>
- AlphaFold DB API 文档: <https://alphafold.ebi.ac.uk/api-docs>
- ESM / ESMFold 官方仓库: <https://github.com/facebookresearch/esm>
- OpenFold 依赖仓库: <https://github.com/aqlaboratory/openfold>
- NVIDIA dllogger 依赖: <https://github.com/NVIDIA/dllogger>
- ColabFold 官方仓库，作为大规模 MSA/AlphaFold2 fallback 参考: <https://github.com/sokrypton/ColabFold>
- LocalColabFold，本地 ColabFold 安装参考: <https://github.com/YoshitakaMo/localcolabfold>
