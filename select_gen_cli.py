#!/usr/bin/env python3
"""
基于阈值筛选 Flavobacterium 高质量基因组
输入：bac_metadata_Flavobacterium_accessions.tsv
输出：输入文件名_<comp>_<cont>_<qual>.tsv

支持命令行自定义阈值：
--comp：checkm2_completeness 下限
--cont：checkm2_contamination 上限
--qual：quality_score 下限
输出文件自动包含阈值后缀，例如：
flavobacterium_90_10_70.tsv

运行示例：
python select_gen_cli.py --comp 90 --cont 10 --qual 70

如果指定输入文件：
python select_gen_cli.py --input /path/to/your/file.tsv --comp 90 --cont 10 --qual 70

# 示例（使用 Windows 下的 Conda Python）
/mnt/e/Envrioment/tensorflow_bio1/python.exe ../code/select_gen_cli.py \
    --input g_Flavobacterium_reserve45_r232.tsv \
    --comp 90 --cont 10 --qual 70
"""

import argparse
from pathlib import Path

import pandas as pd

DEFAULT_INPUT_FILE = Path("H:\\pipeline\\bac120_metadata.tsv\\bac_metadata_Flavobacterium_accessions.tsv")
DEFAULT_COMP_THRESH = 90.0
DEFAULT_CONT_THRESH = 10.0
DEFAULT_QUALITY_THRESH = 70.0


def parse_args():
    parser = argparse.ArgumentParser(
        description="根据 completeness、contamination 和 quality_score 阈值筛选 Flavobacterium 基因组。"
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT_FILE,
        help=f"输入 TSV 文件，默认：{DEFAULT_INPUT_FILE}",
    )
    parser.add_argument(
        "--comp",
        type=float,
        default=DEFAULT_COMP_THRESH,
        help=f"checkm2_completeness 的下限（大于），默认：{DEFAULT_COMP_THRESH}",
    )
    parser.add_argument(
        "--cont",
        type=float,
        default=DEFAULT_CONT_THRESH,
        help=f"checkm2_contamination 的上限（小于），默认：{DEFAULT_CONT_THRESH}",
    )
    parser.add_argument(
        "--qual",
        type=float,
        default=DEFAULT_QUALITY_THRESH,
        help=f"quality_score 的下限（大于），默认：{DEFAULT_QUALITY_THRESH}",
    )
    return parser.parse_args()


def normalize_threshold(value):
    if value.is_integer():
        return str(int(value))
    return str(value).replace(".", "_")


def build_output_path(input_path: Path, comp: float, cont: float, qual: float) -> Path:
    """根据输入文件路径和阈值生成输出文件路径，与输入文件同目录，文件名添加阈值后缀"""
    comp_str = normalize_threshold(comp)
    cont_str = normalize_threshold(cont)
    qual_str = normalize_threshold(qual)
    stem = input_path.stem          # 文件名（不含扩展名）
    suffix = input_path.suffix      # 扩展名（例如 .tsv）
    new_name = f"{stem}_{comp_str}_{cont_str}_{qual_str}{suffix}"
    return input_path.with_name(new_name)


def main():
    args = parse_args()

    input_file = args.input
    comp_thresh = args.comp
    cont_thresh = args.cont
    quality_thresh = args.qual

    if not input_file.exists():
        raise FileNotFoundError(f"输入文件不存在：{input_file}")

    output_file = build_output_path(input_file, comp_thresh, cont_thresh, quality_thresh)

    print(f"输入文件：{input_file}")
    print(f"输出文件：{output_file}")
    print(f"阈值：completeness > {comp_thresh}, contamination < {cont_thresh}, quality_score > {quality_thresh}")

    df = pd.read_csv(input_file, sep="\t", low_memory=False)

    required_cols = ["accession", "checkm2_completeness", "checkm2_contamination"]
    missing = [col for col in required_cols if col not in df.columns]
    if missing:
        raise ValueError(f"输入文件缺少列：{missing}")

    print(f"原始记录数：{len(df)}")
    df_filtered = df[
        (df["checkm2_completeness"] > comp_thresh) &
        (df["checkm2_contamination"] < cont_thresh)
    ].copy()
    print(f"通过初步过滤：{len(df_filtered)}")

    if df_filtered.empty:
        print("警告：没有基因组通过初步过滤，程序退出。")
        return

    df_filtered["accession1"] = df_filtered["accession"].str.replace(r"^(RS_|GB_)", "", regex=True)
    df_filtered["accession2"] = df_filtered["accession1"].str.replace(r"\.[0-9]+$", "", regex=True)
    df_filtered["quality_score"] = (
        df_filtered["checkm2_completeness"] - 5 * df_filtered["checkm2_contamination"]
    )

    df_final = df_filtered[df_filtered["quality_score"] > quality_thresh].copy()
    print(f"通过 quality_score 过滤：{len(df_final)}")

    if df_final.empty:
        print("警告：没有基因组通过 quality_score 过滤。")
        return

    cols = df_final.columns.tolist()
    new_cols = ["accession1", "accession2", "quality_score"]
    for col in new_cols:
        cols.remove(col)
    acc_idx = cols.index("accession")
    final_cols = cols[:acc_idx+1] + new_cols + cols[acc_idx+1:]
    df_final = df_final[final_cols]

    df_final.to_csv(output_file, sep="\t", index=False)
    print(f"处理完成！结果已保存至：{output_file}")


if __name__ == "__main__":
    main()