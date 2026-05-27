# Protein3D 服务器运行手册

目标：把本项目上传到服务器后，为 `ph`、`topt`、`kcat_km` 三个任务生成 PDB 文件，并产出可检查的结构索引。

核心路线：

```text
ph / topt 有 UniProtID
→ 下载 AlphaFold DB 官方 PDB

kcat_km 没有 UniProtID
→ 用 ESMFold 根据蛋白序列预测 PDB

AlphaFold DB 下载失败
→ 可用 ESMFold fallback
```

## 0. 上传项目

本地上传整个 `code_GNN` 目录到服务器，例如：

```bash
rsync -av --exclude results --exclude data/protein3d \
  code_GNN/ user@server:/path/to/code_GNN/
```

服务器进入项目：

```bash
cd /path/to/code_GNN
```

确认数据文件存在：

```bash
ls dataset/
```

应看到：

```text
kcat-km_processed_0.4_data_10fold.csv
ph_largeset_data_clustered_0.4_5fold.csv
topt_data_clustered_0.4_5fold.csv
```

## 1. 建议目录

脚本会自动创建：

```text
data/protein3d/
├── protein_master.csv
├── protein3d_index.csv
└── pdb/
    ├── alphafold_db/
    └── esmfold/
```

`data/protein3d/` 是服务器生成数据，不需要提交 Git。

## 2. 环境准备

建议拆两个环境：

- `enzyme`: 跑索引、下载、验证等轻量脚本。
- `esmfold`: 跑 ESMFold 预测。

### 2.1 enzyme 环境

```bash
conda create -n enzyme python=3.10 -y
conda activate enzyme

pip install pandas biopython tqdm
```

如果后面还要训练模型，再装完整依赖：

```bash
pip install -r requirements.txt
```

### 2.2 esmfold 环境

ESMFold 官方 README 要求 Python `<=3.9`，OpenFold 编译需要 `nvcc`。

```bash
conda create -n esmfold python=3.9 -y
conda activate esmfold

pip install torch
pip install "fair-esm[esmfold]"
pip install 'dllogger @ git+https://github.com/NVIDIA/dllogger.git'
pip install 'openfold @ git+https://github.com/aqlaboratory/openfold.git@4b41059694619831a7db195b7e0988fc4ff3a307'
```

检查 CUDA：

```bash
python - <<'PY'
import torch
print("cuda available:", torch.cuda.is_available())
print("cuda version:", torch.version.cuda)
PY
```

检查 ESMFold 能加载：

```bash
python - <<'PY'
import esm
model = esm.pretrained.esmfold_v1()
print("esmfold ok")
PY
```

## 3. 生成唯一蛋白索引

切回 `enzyme` 环境：

```bash
conda activate enzyme
cd /path/to/code_GNN

python scripts/build_protein_master.py --project_root .
```

预期输出类似：

```text
wrote 15915 unique proteins to .../data/protein3d/protein_master.csv
structure_source
esmfold         12355
alphafold_db     3560
```

含义：

- `alphafold_db`: `ph` / `topt` 中有 UniProtID，优先下载 AlphaFold DB。
- `esmfold`: `kcat_km` 或无 UniProtID 样本，用 ESMFold 预测。

## 4. 下载 AlphaFold DB PDB

仍在 `enzyme` 环境：

```bash
python scripts/download_alphafold_db.py \
  --project_root . \
  --master_csv data/protein3d/protein_master.csv \
  --out_dir data/protein3d/pdb/alphafold_db
```

先小规模测试：

```bash
python scripts/download_alphafold_db.py \
  --project_root . \
  --limit 5 \
  --sleep 0.2
```

成功后再全量跑。

下载结果：

```text
data/protein3d/pdb/alphafold_db/*.pdb
```

脚本会更新 `protein_master.csv`：

- `status=downloaded`: 成功。
- `status=afdb_failed`: API 查不到、网络失败、没有 PDB URL 等。

如果服务器需要代理，先配置服务器环境变量：

```bash
export HTTPS_PROXY=http://proxy_host:proxy_port
export HTTP_PROXY=http://proxy_host:proxy_port
```

## 5. 跑 ESMFold

切到 `esmfold` 环境：

```bash
conda activate esmfold
cd /path/to/code_GNN
```

先 smoke test：

```bash
python scripts/run_esmfold_batch.py \
  --project_root . \
  --master_csv data/protein3d/protein_master.csv \
  --out_dir data/protein3d/pdb/esmfold \
  --device cuda \
  --chunk_size 128 \
  --limit 3
```

成功后全量跑：

```bash
python scripts/run_esmfold_batch.py \
  --project_root . \
  --master_csv data/protein3d/protein_master.csv \
  --out_dir data/protein3d/pdb/esmfold \
  --device cuda \
  --chunk_size 128
```

如果显存不足：

```bash
python scripts/run_esmfold_batch.py \
  --project_root . \
  --device cuda \
  --chunk_size 64
```

仍 OOM 再降：

```bash
python scripts/run_esmfold_batch.py \
  --project_root . \
  --device cuda \
  --chunk_size 32
```

AlphaFold DB 失败样本用 ESMFold 补：

```bash
python scripts/run_esmfold_batch.py \
  --project_root . \
  --include_afdb_failed \
  --device cuda \
  --chunk_size 128
```

输出：

```text
data/protein3d/pdb/esmfold/*.pdb
```

## 6. 验证结构覆盖率

切回 `enzyme` 环境：

```bash
conda activate enzyme
cd /path/to/code_GNN

python scripts/validate_pdb_coverage.py \
  --project_root . \
  --master_csv data/protein3d/protein_master.csv \
  --output data/protein3d/protein3d_index.csv \
  --min_coverage 0.8
```

输出：

```text
data/protein3d/protein3d_index.csv
```

重点看这些列：

- `pdb_path`: PDB 文件路径。
- `num_ca`: CA 原子数量。
- `coverage`: `num_ca / len(sequence)`。
- `mean_plddt`: PDB B-factor 列均值，AlphaFold DB 和 ESMFold 都把 pLDDT 放这里。
- `structure_status`: 结构状态。

状态解释：

```text
structure_ok   正常
low_coverage   CA 数量覆盖不足
missing_pdb    没有 PDB 文件
invalid_pdb    PDB 存在但没有 CA
```

## 7. 推荐一键顺序

```bash
cd /path/to/code_GNN

conda activate enzyme
python scripts/build_protein_master.py --project_root .

python scripts/download_alphafold_db.py --project_root .

conda activate esmfold
python scripts/run_esmfold_batch.py \
  --project_root . \
  --device cuda \
  --chunk_size 128

python scripts/run_esmfold_batch.py \
  --project_root . \
  --include_afdb_failed \
  --device cuda \
  --chunk_size 128

conda activate enzyme
python scripts/validate_pdb_coverage.py --project_root .
```

## 8. SLURM 示例

如果服务器用 SLURM，先跑 AFDB 下载在 CPU 节点：

```bash
#!/bin/bash
#SBATCH --job-name=afdb_download
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=logs/afdb_%j.out

source ~/.bashrc
conda activate enzyme
cd /path/to/code_GNN

python scripts/build_protein_master.py --project_root .
python scripts/download_alphafold_db.py --project_root .
```

ESMFold 用 GPU 节点：

```bash
#!/bin/bash
#SBATCH --job-name=esmfold
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=72:00:00
#SBATCH --output=logs/esmfold_%j.out

source ~/.bashrc
conda activate esmfold
cd /path/to/code_GNN

python scripts/run_esmfold_batch.py \
  --project_root . \
  --device cuda \
  --chunk_size 128

python scripts/run_esmfold_batch.py \
  --project_root . \
  --include_afdb_failed \
  --device cuda \
  --chunk_size 128
```

验证：

```bash
#!/bin/bash
#SBATCH --job-name=pdb_validate
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/validate_%j.out

source ~/.bashrc
conda activate enzyme
cd /path/to/code_GNN

python scripts/validate_pdb_coverage.py --project_root .
```

提交前创建日志目录：

```bash
mkdir -p logs
```

## 9. 常见问题

### AlphaFold DB 403 / timeout

多半是服务器网络、代理或防火墙。先测试：

```bash
python - <<'PY'
import urllib.request
url = "https://alphafold.ebi.ac.uk/api/prediction/P00520"
print(urllib.request.urlopen(url, timeout=30).status)
PY
```

失败则配置代理或换可访问外网节点。

### ESMFold OpenFold 安装失败

确认：

```bash
nvcc --version
python - <<'PY'
import torch
print(torch.__version__)
print(torch.version.cuda)
PY
```

PyTorch CUDA 版本和 `nvcc` 不匹配时，OpenFold 编译容易失败。

### ESMFold OOM

按顺序处理：

1. 降 `--chunk_size 128 → 64 → 32`。
2. 确认只跑 1 个 ESMFold 进程占 GPU。
3. 对极长序列单独处理。

### 中断后继续

脚本会跳过已有 PDB。中断后直接重跑原命令即可。

## 10. 官方资料

- AlphaFold 官方代码：<https://github.com/google-deepmind/alphafold>
- AlphaFold DB 说明：<https://github.com/google-deepmind/alphafold/blob/main/afdb/README.md>
- AlphaFold DB API：<https://alphafold.ebi.ac.uk/api-docs>
- ESM / ESMFold：<https://github.com/facebookresearch/esm>
- OpenFold：<https://github.com/aqlaboratory/openfold>
- NVIDIA dllogger：<https://github.com/NVIDIA/dllogger>
- ColabFold：<https://github.com/sokrypton/ColabFold>
- LocalColabFold：<https://github.com/YoshitakaMo/localcolabfold>
