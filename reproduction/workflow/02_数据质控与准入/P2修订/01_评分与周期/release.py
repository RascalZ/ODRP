"""Compile text, primary figure sources, annotation ranges and independent checks for integration."""
from pathlib import Path
import hashlib
import json
import re
from xml.etree import ElementTree
import pandas as pd
import numpy as np
from PIL import Image

from scores import OUT,ROOT

P1=ROOT/"02_数据质控与准入/P1修订/02_机制与外推"
P1SC=ROOT/"02_数据质控与准入/P1修订/04_单细胞评测"
DL=ROOT/"05_论文与图表/05_P0修订候选稿/offline/download"
METHODS=("对每个细胞，以作者质控后的 CellBender 校正 UMI 在全部 30,006 个基因内排序。"
    "CS 使用从高到低的平均秩，零表达参与并列。对某臂 m 个映射基因，设升序排列的命中秩为 rᵢ、背景为 N，"
    "计算 A=maxᵢ(i/m−rᵢ/N) 与 B=maxᵢ(rᵢ/N−(i−1)/m)，A>B 时 ES=A，否则 ES=−B。"
    "敏感、耐药两臂 ES 异号时 CS=(ES敏感−ES耐药)/2，同号或乘积为零时 CS=0。"
    "CS 的原始数值条件为两臂均映射到 1 至 N−1 个相互独立的基因，表达向量须有变异且有限。"
    "同向双峰可给出算法零；单侧完全未检出另记覆盖缺失，其原始数值只作诊断。"
    "双向 singscore 取从低到高的最小并列秩。对每个映射臂，U=(平均秩−(m+1)/2)/(N−m)，"
    "总分为 U敏感−U耐药。总分为零表示两臂归一化平均秩相等。项目正式计分要求每侧至少映射 5 个基因，"
    "且每个细胞每侧至少检出 1 个基因；未达条件者在正式分数中记缺失。"
    "阑尾癌 GSE303732 原始、双侧检出、匹配三层使用相同的原 CS 细胞周期标签。"
    "匹配在每株的全基因检出数四分位和药物敏感、耐药两臂各自精确检出数均相同的层内进行；"
    "对有两状态的层汇总细胞对，按胜出数加半数平分除以总配对数。两药另在完全相同的条码和层中比较，"
    "并用去除两药签名成员的周期标签做敏感性分析。")
RESULTS=("在胰腺类器官中，原签名对紫杉醇实测药敏的排序一致率为 Tiriac 33.0%（95% 区间 22.9%–43.8%，37 株）"
    "和长海 51.1%（39.3%–63.0%，39 株）；奥沙利铂分别为 58.3%（47.1%–68.4%，36 株）"
    "和 42.5%（31.3%–54.8%，39 株）。两个队列的 RNA 相对药筛时序均未确证。"
    "在阑尾癌 6 株、3 位供者的 25,103 个细胞中，紫杉醇 CS 在 12 个株内 S 或 G2/M 对 G1 样比较中的胜出概率，"
    "依次为原始 55.4%–65.8%、双侧检出 46.6%–54.7%、匹配 48.8%–54.2%。"
    "奥沙利铂在全部细胞中均达到双侧检出条件，原始与双侧检出 CS 均为 50.0%–51.6%，"
    "匹配后 12 项均为 50.0%。其 25,035 个细胞（99.73%）两臂 ES 同为正而 CS 归零；"
    "12 项匹配比较的 8,197 个细胞对全部同分。以同一批细胞、相同状态标签和同一匹配层计算奥沙利铂 singscore，"
    "前两层均为 53.2%–70.3%，匹配后为 56.0%–74.4%（12/12 高于 50%）。"
    "奥沙利铂精确匹配中没有任何层的两状态各含至少 5 个细胞。再将两药限制于完全相同的细胞和四个臂均匹配的层时，"
    "每个比较仅 4–63 对，奥沙利铂 singscore 的范围扩大至 46.2%–100.0%。"
    "这些差异反映评分公式、检出与匹配支持，逐细胞缺少药敏终点，无法据此判定药物反应与周期之间的生物学耦合。")
CAP3=("图 3　条码质控、药物签名覆盖与单细胞排序稳定性。A，15 项研究 94 个文库的 373,819 个输入条码中，"
    "333,386 个纳入、40,433 个排除；柱顶数字为纳入数。B，各文库×药物的可比 Hallmark 组合取"
    "校正后减去同条码原始 Spearman ρ 的中位数；白线分隔研究。8×94 个格中 730 格可估，22 格为灰色。"
    "格值 −0.514 至 +0.690 均在关于零对称的 −0.70 至 +0.70 色标内。"
    "38,800 项组合中，25,749 项完整校正、11,799 项部分校正、1,252 项无法估计。"
    "C，阑尾癌六株中八药达到两臂映射与检出要求的细胞比例。D，三个供者文库各固定 72 个条码，"
    "分别比较全深度与两次半深度、相同签名不同评分法、同一评分法下 RNAactDrug 与 Li 签名的排序。"
    "每对比较限共同合格条码。")
CAP4=("图 4　紫杉醇、奥沙利铂的类器官药敏排序与周期敏感性。A，原签名分数与 −AUC 的株对排序一致率及 95% 重抽区间。"
    "Tiriac 紫杉醇用 RNAactDrug、长海紫杉醇用 Tiriac S5B，奥沙利铂均用 RNAactDrug。"
    "奥沙利铂在 Tiriac 为 58.3%（36 株）、长海为 42.5%（39 株）。B，按 PurIST 与 Moffitt 分层显示实际 AUC，"
    "点为基底样单株，空心菱形为参照组中位数。纳入 Tiriac 的 37 株、长海的 38 株导管腺癌；另 1 株长海 IPMN "
    "纳入其余回顾性 bulk 分析。C，上方热图为去共享基因后分别调整 G2/M、E2F 或 S 期信号所得偏秩相关。"
    "下方每条轨迹代表阑尾癌 GSE303732 的一株、一种状态与同株 G1 样细胞的比较。"
    "横轴依次为所有细胞、药物两臂均有检出、在相同检出深度四分位与精确双臂检出数内配对；"
    "奥沙利铂另列双臂检出数按株内四分位分箱后的结果。纵轴为比较状态分数较高的概率，平分计半。蓝色圆点为 S 期，橙色三角为 G2/M。"
    "中图和右图共用奥沙利铂条码及所有纳排条件；紫杉醇敏感臂仅映射 3 个基因，其正式 singscore 不满足发布资格。"
    "D，在相同的两个 PDO 队列比较全细胞系训练（圆点）与实体瘤训练（菱形），括号内为各自的训练细胞系数。"
    "横线为供者重抽的 95% 区间。长海紫杉醇空心圆表示原签名敏感臂仅 19/25 可测。"
    "两胰腺队列的 RNA 相对体外药筛时序均未确证。")


def main():
    scores=pd.read_csv(OUT/"same-barcode-scores.csv.gz",float_precision="round_trip")
    cycle=pd.read_csv(OUT/"stock-cycle-contrasts.csv")
    independent=pd.read_csv(OUT/"independent-dense-checks.csv")
    eligible=pd.read_csv(OUT/"zero-and-coverage-audit.csv")
    sc=cycle.query("score == 'CS' and drug == 'Oxaliplatin' and phase_labels == 'phase' and scheme == 'drug_specific' and stage == 'matched'")
    assert len(sc)==12 and sc.tie.sum()==sc.pairs.sum()==8197 and not sc.strata_with_5_each.any()
    groups=cycle.loc[cycle.score.eq("singscore")&cycle.drug.eq("Oxaliplatin")&cycle.phase_labels.eq("phase")&
                     cycle.scheme.eq("identical_cells_and_strata")&cycle.stage.eq("matched")]
    assert groups.pairs.min()==4 and groups.pairs.max()==63
    a=pd.read_csv(P1/"4A_整体排序.csv")
    fig3B=pd.read_csv(P1SC/"library-hallmark-adjustment.csv").delta
    rho=pd.read_csv(DL/"qc-hallmark.csv.gz",usecols=["adjustment_delta"]).adjustment_delta
    info={"methods_zh":METHODS,"results_zh":RESULTS,"caption3_zh":CAP3,"caption4_zh":CAP4,
        "figure3":"figure3.png","figure4":"figure4.png","cells":25103,"libraries":3,"lines":6,"donors":3,
        "source_genes":30006,"scores_rows":len(scores),"recalculated_full_profiles":scores.groupby("drug").size().to_dict(),
        "counts":eligible.to_dict("records"),"figure4A":a.to_dict("records"),
        "figure3B":{"library_drug_medians_min":fig3B.min(),"library_drug_medians_max":fig3B.max(),
            "colour_limits":[-.7,.7],"individual_delta_min":rho.min(),"individual_delta_max":rho.max(),
            "finite_library_drug_medians":int(fig3B.notna().sum()),"possible_library_drug_cells":94*8},
        "source_urls":{"CS":"https://doi.org/10.1093/nar/gkae994","singscore":"https://doi.org/10.1186/s12859-018-2435-4",
            "GEO":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303732"},
        "figure_source_tables":{"3A":(P1SC/"study-barcode-flow.csv").relative_to(ROOT).as_posix(),
            "3B":(P1SC/"library-hallmark-adjustment.csv").relative_to(ROOT).as_posix(),
            "3C":(DL/"eight-drug-coverage-pilot.csv").relative_to(ROOT).as_posix(),"3D":(P1SC/"paired-comparisons.csv").relative_to(ROOT).as_posix(),
            "4A":(P1/"4A_整体排序.csv").relative_to(ROOT).as_posix(),"4B":(P1/"逐株_亚型周期签名与药敏.csv").relative_to(ROOT).as_posix(),
            "4C_bulk":(P1/"4C_bulk周期偏秩相关.csv").relative_to(ROOT).as_posix(),"4C_sc":"stock-cycle-contrasts.csv",
            "4C_binned":"../06_审稿核对/oxaliplatin-cycle-matching.csv","4D":"../06_审稿核对/external-concordance.csv"},
        "audit":{"dense_oracle_profiles":len(independent),"dense_oracle_max_abs":independent.iloc[:,3:].max().to_dict(),
            "archived_singscore_checked":50206,"archived_paclitaxel_cs_checked":25103,
            "archived_phase_contrasts_counts_reproduced":36,"oxaliplatin_matched_CS_tied_pairs":int(sc.tie.sum()),
            "oxaliplatin_matched_strata_with_each_state_ge5":0}}
    for stem in ["figure3","figure4"]:
        svg=(OUT/(stem+".svg")).read_text(encoding="utf-8")
        captions=re.findall(r"<!-- (.*?) -->",svg)
        assert captions and not any(re.search(r"[\u3400-\u9fff]",t) for t in captions)
        info["audit"][stem+"_english_labels"]=len(captions)
        with Image.open(OUT/(stem+".png")) as im:
            info["audit"][stem+"_pixels"]=list(im.size)
    (OUT/"summary.json").write_text(json.dumps(info,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf8")
    agg=pd.read_csv(OUT/"contrast-summary.csv")
    table=agg.loc[agg.scheme.eq("drug_specific")&agg.phase_labels.eq("phase")].copy()
    table.to_csv(OUT/"three-stage-main.csv",index=False,encoding="utf-8-sig")
    output={}
    for path in sorted(OUT.glob("*")):
        if path.is_file() and not path.name.startswith(("output-sha256","preview")):
            with path.open("rb") as fh:
                output[path.name]=hashlib.file_digest(fh,"sha256").hexdigest()
    (OUT/"output-sha256.json").write_text(json.dumps(output,ensure_ascii=False,indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    main()
