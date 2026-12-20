"""Render figures for completed screening stages and map each to its source data."""
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw, Fragments, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold


EXPT = Path(__file__).resolve().parents[1] / "experiment"
OUT = EXPT / "figures"
TEAL, BLUE, ORANGE, GRAY, LIGHT = "#12756B", "#315E8F", "#A94F1C", "#4F5963", "#B3C2CB"
MODEL_LABELS = {"median": "Train median", "rf": "Random forest", "dmpnn": "D-MPNN"}


def read(path):
    return pd.read_csv(EXPT / path)


def project_font():
    choices = {font.name for font in matplotlib.font_manager.fontManager.ttflist}
    return next((name for name in ["Malgun Gothic", "Noto Sans CJK KR", "AppleGothic"] if name in choices), "DejaVu Sans")


def axes_style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(colors=GRAY, labelsize=9, length=3)
    ax.set_axisbelow(True)


def save(fig, name, caption, sources):
    target = OUT / name
    fig.savefig(target, dpi=260, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return figure_entry(target, caption, sources)


def figure_entry(target, caption, sources):
    return {"file": target.relative_to(EXPT.parent).as_posix(), "caption_ko": caption,
            "source_sha256": {f"experiment/{s}": hashlib.sha256((EXPT / s).read_bytes()).hexdigest() for s in sources},
            "figure_sha256": hashlib.sha256(target.read_bytes()).hexdigest()}


def properties():
    sources = ["properties/predictions.csv", "properties/decisions.csv", "properties/endpoints.json"]
    data = read(sources[0]).merge(read(sources[1])[["id", "property_pass"]], validate="1:1", on="id")
    eligible = data.ro5_violations <= 1
    kept = data.property_pass.astype(bool)
    assert (kept == (eligible & (data.pred_logS >= -4))).all()
    fig, (ax, comparison) = plt.subplots(1, 2, figsize=(8.25, 3.2), width_ratios=[1.48, 1], layout="constrained")
    for mask, col, label in [(eligible & ~kept, "#7799B8", "Below logS cutoff"), (kept, TEAL, "Retained")]:
        ax.scatter(data.loc[mask, "pred_logS"], data.loc[mask, "hERG"], s=13, alpha=.65, c=col, edgecolors="none", label=label)
    ax.axvline(-4, lw=1, color=ORANGE, ls="--")
    ax.set(xlabel="Predicted solubility, logS (log₁₀ mol/L)", ylabel="Predicted hERG blockade probability",
           ylim=(-.035, 1.035), title="A   Solubility and hERG risk")
    ax.legend(frameon=False, fontsize=8, loc="lower left", bbox_to_anchor=(-.04, -0.43), ncols=2)
    cutoffs = [-4.5, -4.0, -3.5]
    counts = [int((eligible & (data.pred_logS >= cut)).sum()) for cut in cutoffs]
    bars = comparison.barh(range(3), counts, height=.55, color=[LIGHT, TEAL, LIGHT])
    comparison.set_yticks(range(3), [f"logS ≥ {v:.1f}" for v in cutoffs])
    comparison.invert_yaxis()
    comparison.set_xlim(0, max(counts)*1.25)
    comparison.bar_label(bars, padding=4, fontsize=10)
    comparison.set(xlabel="Compounds passing Ro5 and logS", title="B   Threshold sensitivity")
    comparison.xaxis.set_major_locator(MaxNLocator(4, integer=True)); comparison.grid(axis="x", alpha=.2)
    for a in [ax, comparison]: axes_style(a)
    return save(fig, "properties.png",
                f"Ro5 위반이 1개 이하인 {eligible.sum():,}개 후보의 예측 용해도와 hERG 차단 확률. 세 용해도 기준을 적용하면 각각 {counts[0]}, {counts[1]}, {counts[2]}개가 남는다. hERG는 후속 검토 지표다.", sources)


def activity():
    sources = ["activity/test_predictions.csv", "activity/metrics.csv", "activity/model_card.json"]
    data, stats = read(sources[0]), read(sources[1])
    card = json.loads((EXPT / sources[2]).read_text(encoding="utf-8"))
    chosen = card["model_chosen_by_validation_MAE"]
    fig, (ax, bars) = plt.subplots(1, 2, figsize=(8.25, 3.3), width_ratios=[1.02, 1.16], layout="constrained")
    x, y = data["observed_pIC50"], data[f"{chosen}_pIC50"]
    limits = [min(x.min(), y.min())-.15, max(x.max(), y.max())+.15]
    ax.plot(limits, limits, ls="--", color=GRAY, lw=1)
    ax.scatter(x, y, alpha=.57, s=15, color=TEAL, edgecolors="none")
    ax.set(xlim=limits, ylim=limits, aspect="equal", xlabel="Measured pIC₅₀", ylabel="Predicted pIC₅₀", title=f"A   {MODEL_LABELS[chosen]} on held-out scaffolds")
    m = stats.pivot(index="model", columns="split", values="MAE").loc[list(MODEL_LABELS)]
    for offset, split, color in [(-.18, "val", LIGHT), (.18, "test", BLUE)]:
        rectangles = bars.barh(np.arange(len(m)) + offset, m[split], height=.31, color=color, label=split.capitalize())
        bars.bar_label(rectangles, padding=3, fmt="%.2f", fontsize=8)
    bars.set_yticks(range(len(m)), [MODEL_LABELS[k] for k in m.index])
    bars.invert_yaxis(); bars.set_xlim(0, m.max().max()*1.22)
    bars.legend(frameon=False, loc="lower left", bbox_to_anchor=(0,-.36), ncols=2, fontsize=9)
    bars.set(xlabel="Mean absolute error (pIC₅₀ units)", title="B   Prediction error by split")
    bars.grid(axis="x", alpha=.2)
    for a in [ax, bars]: axes_style(a)
    return save(fig, "activity_validation.png", f"학습·검증과 골격을 분리한 시험 물질 {len(x):,}개의 관측값과 {MODEL_LABELS[chosen]} 예측값. 모델 선택은 검증 MAE를 사용했고, 오른쪽은 같은 분할에서의 기준 모델과 비교한 결과다.", sources)


def funnel():
    src = "selection/counts.csv"
    data = read(src)
    values, labels = data["n"].astype(int).to_list(), data["stage"].astype(str).to_list()
    if not values or max(values) <= 0:
        raise ValueError("Invalid candidate counts")
    fig, ax = plt.subplots(figsize=(8.2, max(2.8, .39*len(values)+1)), layout="constrained")
    bars = ax.barh(range(len(values)), values, color=[LIGHT]*(len(values)-1)+[TEAL], height=.62)
    ax.set_yticks(range(len(values)), [label.replace("_"," ") for label in labels], fontfamily=project_font())
    ax.invert_yaxis(); ax.set_xlim(0, max(values)*1.16)
    ax.bar_label(bars, labels=[f"{v:,}" for v in values], padding=4, fontsize=9)
    ax.set(xlabel="Compound count", title="Candidate selection")
    ax.xaxis.set_major_locator(MaxNLocator(6,integer=True)); ax.grid(axis="x",alpha=.2)
    axes_style(ax)
    return save(fig, "selection_counts.png", "단계별 후보 수. 단계의 정의와 계산 실패는 counts.csv 및 해당 단계의 판정 파일을 따른다.", [src])


def scaffold_coverage():
    sources = ["data/library_audit.csv","expansion/preprocessing.csv","expansion/summary.json"]
    base = read(sources[0])
    extra = read(sources[1]).sort_values("hash_rank")
    boundary = len(base)
    assert list(extra.hash_rank) == list(range(boundary+1,boundary+len(extra)+1))
    seen, cumulative = set(), [0]
    for rec in pd.concat([base,extra],ignore_index=True).itertuples():
        if rec.status == "included":
            assert isinstance(rec.scaffold,str) and rec.scaffold
            seen.add(rec.scaffold)
        cumulative.append(len(seen))
    facts = json.loads((EXPT/sources[2]).read_text(encoding="utf-8"))
    assert (cumulative[boundary],cumulative[-1]) == (facts["primary_scaffolds"],facts["union_scaffolds"])
    fig, ax = plt.subplots(figsize=(6.5,3.0),layout="constrained")
    ax.plot(range(boundary+1), cumulative[:boundary+1],color=BLUE,label="Initial sample",lw=2.2)
    ax.plot(range(boundary,len(cumulative)), cumulative[boundary:],color=TEAL,label="Expansion",lw=2.2)
    for x,offset in [(boundary,(6,4)), (len(cumulative)-1,(-34,-18))]:
        ax.scatter(x,cumulative[x],color=GRAY,s=18)
        ax.annotate(f"{cumulative[x]:,}",(x,cumulative[x]),xytext=offset,textcoords="offset points")
    ax.set(xlabel="ChEMBL compounds sampled in fixed hash order", ylabel="Distinct Murcko scaffolds",
           title="Structural coverage of the two samples")
    ax.grid(axis="y",alpha=.16)
    ax.legend(frameon=False,loc="upper left")
    axes_style(ax)
    return save(fig,"scaffold_coverage.png",
                f"원본 표본 추출 순서에 따른 고유 골격 누적 수. 기본 표본의 {cumulative[boundary]:,}개에서 "
                f"확장 후 {cumulative[-1]:,}개가 되었다. 제외된 구조는 골격 수에 추가하지 않았다.",sources)


def reinvent():
    """What the generative model reached that the fixed sample never held."""
    sources = ["reinvent/scored.csv", "reinvent/summary.json",
               "selection/finalists.csv"]
    scored = read(sources[0])
    facts = json.loads((EXPT / sources[1]).read_text(encoding="utf-8"))
    finalists = read(sources[2])
    assert len(scored) == facts["valid_and_new"]
    assert int(scored.novel_scaffold.sum()) == facts["novel_scaffold_compounds"]

    fig, (left, right) = plt.subplots(1, 2, figsize=(6.9, 2.9), layout="constrained")

    novel = scored[scored.novel_scaffold]
    known = scored[~scored.novel_scaffold]
    bins = np.linspace(scored.pred_pIC50.min(), scored.pred_pIC50.max(), 26)
    left.hist([known.pred_pIC50, novel.pred_pIC50], bins=bins, stacked=True,
              color=[LIGHT, TEAL], label=["Scaffold already sampled", "New scaffold"])
    for value in finalists.rf_pIC50:
        left.axvline(value, color=ORANGE, lw=1.4, ls="--")
    left.annotate("Screen finalists", (float(finalists.rf_pIC50.max()), 0),
                  xytext=(4, 46), textcoords="offset points", color=ORANGE, fontsize=8)
    left.set(xlabel="Predicted pIC$_{50}$", ylabel="Generated molecules",
             title="Predicted activity")
    left.legend(frameon=False, fontsize=8, loc="upper left")
    left.grid(axis="y", alpha=.16)
    axes_style(left)

    right.scatter(known.tanimoto_to_input, known.pred_pIC50, s=7, color=LIGHT,
                  edgecolors="none", label="Scaffold already sampled")
    right.scatter(novel.tanimoto_to_input, novel.pred_pIC50, s=7, color=TEAL,
                  edgecolors="none", label="New scaffold")
    right.scatter(np.ones(len(finalists)), finalists.rf_pIC50, s=34, color=ORANGE,
                  marker="D", edgecolors="white", linewidths=.8, zorder=3,
                  label="Screen finalists")
    right.set(xlabel="Tanimoto similarity to the seed structure",
              ylabel="Predicted pIC$_{50}$",
              title="Distance from the seeds")
    right.legend(frameon=False, fontsize=8, loc="lower left",
                 handletextpad=.3, borderpad=.1)
    right.grid(alpha=.16)
    axes_style(right)

    return save(fig, "reinvent_space.png",
                f"REINVENT4 Mol2Mol이 최종 후보 3개에서 생성한 분자 {facts['valid_and_new']:,}개의 "
                f"예측 활성과 씨앗 구조와의 유사도. 녹색은 기본 표본에 없던 골격 "
                f"{facts['novel_scaffold_compounds']:,}개다. 주황 표시는 선별이 고른 후보 3개의 "
                f"예측값이다. 모두 예측값이며 측정된 적이 없다.", sources)


def reinvent_docking():
    """How the generated structures sit in the pocket next to the finalists."""
    sources = ["reinvent/docking_summary.json", "reinvent/docking/scores.csv",
               "docking/scores.csv"]
    facts = json.loads((EXPT / sources[0]).read_text(encoding="utf-8"))
    assert facts["pose_criteria_pass"] == len(facts["generated"])

    made = facts["generated"]
    chosen = facts["finalists_same_protocol"]
    labels = [r["id"].replace("REINVENT_", "R") for r in made] + list(chosen)
    affinity = ([r["affinity_kcal_mol"] for r in made]
                + [v["affinity_kcal_mol"] for v in chosen.values()])
    pose = ([r["cnn_pose_score"] for r in made]
            + [v["cnn_pose_score"] for v in chosen.values()])
    colours = [TEAL] * len(made) + [ORANGE] * len(chosen)

    fig, (left, right) = plt.subplots(1, 2, figsize=(6.9, 2.9), layout="constrained")

    order = np.argsort(affinity)
    positions = np.arange(len(labels))
    left.barh(positions, [affinity[i] for i in order],
              color=[colours[i] for i in order], height=.62)
    left.set_yticks(positions, [labels[i] for i in order], fontsize=8)
    # The bars run leftwards from zero, so the value sits inside the bar at
    # the zero end; put at the bar's tip it lands on top of the tick labels.
    for position, index in zip(positions, order):
        left.annotate(f"{affinity[index]:.2f}", (0, position),
                      xytext=(-5, 0), textcoords="offset points", fontsize=7.5,
                      ha="right", va="center", color="white")
    left.set(xlabel="GNINA affinity (kcal/mol)", title="Affinity in the same pocket")
    left.grid(axis="x", alpha=.16)
    axes_style(left)

    shared = [r["contacts_shared_with_NN1_crystal"] for r in made]
    total = [r["contacts"] for r in made]
    spots = np.arange(len(made))
    right.bar(spots, total, color=LIGHT, width=.6, label="All contacts")
    right.bar(spots, shared, color=TEAL, width=.6,
              label="Also made by the co-crystal ligand")
    for spot, (part, whole) in enumerate(zip(shared, total)):
        right.annotate(f"{part}/{whole}", (spot, whole), xytext=(0, 3),
                       textcoords="offset points", ha="center", fontsize=8)
    right.set_xticks(spots, [r["id"].replace("REINVENT_", "R") for r in made],
                     fontsize=8)
    right.set(ylabel="Pocket contacts", title="Contacts shared with NN1")
    right.set_ylim(0, max(total) + 7)
    right.legend(frameon=False, fontsize=7.5, loc="upper center",
                 handletextpad=.4, borderpad=.1)
    right.grid(axis="y", alpha=.16)
    axes_style(right)

    names = ", ".join(r["id"] for r in made)
    return save(fig, "reinvent_docking.png",
                f"생성 구조 {len(made)}개({names})를 선별과 같은 수용체·결정수·GNINA 설정으로 "
                f"도킹한 결과. 주황은 선별이 고른 최종 후보 3개의 같은 프로토콜 값이다. "
                f"오른쪽은 각 자세의 포켓 접촉 중 공결정 리간드 NN1도 만드는 잔기의 수다. "
                f"모두 계산값이며 측정된 적이 없다.", sources)


def structures():
    sources = ["selection/finalists.csv", "properties/predictions.csv"]
    candidates = read(sources[0])[["id", "smiles"]]
    data = candidates.merge(read(sources[1])[["id", "pred_logS", "hERG"]], on="id", validate="1:1")
    assert len(data) == len(candidates)
    features = []
    columns = ["id","smiles","formula","scaffold","rings","aromatic_rings","amide_groups",
               "ether_groups","sulfonamide_groups","halogen_atoms","unassigned_tetrahedral_centers"]
    for row in data.itertuples():
        mol = Chem.MolFromSmiles(row.smiles)
        centers = Chem.FindMolChiralCenters(mol,includeUnassigned=True,useLegacyImplementation=False)
        features.append([row.id, row.smiles, rdMolDescriptors.CalcMolFormula(mol),
                         MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or "(acyclic)",
                         rdMolDescriptors.CalcNumRings(mol),rdMolDescriptors.CalcNumAromaticRings(mol),
                         Fragments.fr_amide(mol),Fragments.fr_ether(mol),Fragments.fr_sulfonamd(mol),
                         sum(a.GetAtomicNum() in (9,17,35,53) for a in mol.GetAtoms()),
                         sum(label=="?" for _,label in centers)])
    feature_path = "selection/structure_features.csv"
    pd.DataFrame(features,columns=columns).to_csv(EXPT/feature_path,index=False)
    sources.append(feature_path)
    if data.empty:
        return None
    fig, axes = plt.subplots(1, len(data), figsize=(2.68*len(data), 2.85), squeeze=False, layout="constrained")
    for ax, row in zip(axes[0], data.itertuples()):
        mol = Chem.MolFromSmiles(row.smiles)
        scaffold = MurckoScaffold.GetScaffoldForMol(mol)
        atoms = mol.GetSubstructMatch(scaffold) if scaffold.GetNumAtoms() else ()
        img = Draw.MolToImage(mol, size=(520,330), highlightAtoms=list(atoms), highlightColor=(.75,.89,.85))
        ax.imshow(img)
        ax.set_title(row.id, fontsize=10)
        ax.text(.5,-.015,f"logS  {row.pred_logS:.2f}     hERG  {row.hERG:.2f}", transform=ax.transAxes, ha="center", fontsize=9)
        ax.axis("off")
    return save(fig, "finalist_structures.png", "최종 후보의 구조에서 녹색은 Bemis–Murcko 골격이다. 숫자는 예측 용해도와 hERG 차단 확률이다.", sources)


def docking_scatter():
    sources = ["selection/pilot.csv", "docking/redock.csv", "docking/scores.csv", "selection/finalists.csv"]
    pilot, redock, scores, finalists = [read(source) for source in sources]
    assert len(redock) == 1 and str(redock.iloc[0]["pass"]).lower() in {"1", "true"}
    assert redock.engine.str.upper().eq("GNINA").all() and redock.top1_symmetry_rmsd_A.iloc[0] <= 2
    assert scores.engine.str.upper().eq("GNINA").all() and scores.id.is_unique
    assert set(scores.id) == set(pilot.id) and set(finalists.id) <= set(pilot.id)
    results = pilot[["id", "pred_pIC50", "pilot_group"]].merge(
        scores.loc[scores.status == "success", ["id", "cnn_pose_score"]], on="id", validate="1:1")
    if results.empty:
        return None
    assert results.cnn_pose_score.between(0, 1).all()
    fig, ax = plt.subplots(figsize=(7.9, 3.15), layout="constrained")
    for group, label, color in [("priority", "Activity priority", TEAL), ("exploration", "Exploration", ORANGE)]:
        points = results[results.pilot_group == group]
        if len(points):
            ax.scatter(points.pred_pIC50, points.cnn_pose_score, s=43, color=color, alpha=.84,
                       edgecolors="white", linewidths=.6, label=f"{label} (n = {len(points)})")
    for rank, cid in enumerate(finalists.id, start=1):
        point = results.set_index("id").loc[cid]
        ax.scatter(point.pred_pIC50, point.cnn_pose_score, s=150, marker=["o", "s", "D"][(rank-1) % 3],
                   facecolors="none", edgecolors="#273847", linewidths=1.25, label=f"#{rank}  {cid}")
    ax.axhline(.5, color=GRAY, lw=1, ls="--", label="Pose score cutoff (0.5)")
    ax.set(xlabel="Predicted enzyme inhibition, pIC₅₀", ylabel="GNINA CNN pose score",
           title="Activity prediction and docking poses", ylim=(max(-.04, min(.5, results.cnn_pose_score.min())-.09), 1.025))
    ax.margins(x=.12); ax.grid(alpha=.14)
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.01, .50), fontsize=9, labelspacing=.85)
    axes_style(ax)
    return save(fig, "activity_docking.png",
                f"재도킹 검증을 통과한 설정에서 실제 도킹에 성공한 {len(results)}개의 활성 예측값과 GNINA 첫 자세 점수. "
                f"점선은 미리 정한 자세 점수 기준이며 테두리 기호는 최종 선정한 {len(finalists)}개 구조를 가리킨다. "
                "CNN 자세 점수는 자세의 타당성에 대한 모델 출력이다.", sources)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family":"DejaVu Sans", "axes.titlelocation":"left", "axes.titlesize":11,
                         "axes.titleweight":"bold", "axes.labelsize":10, "text.color":"#202D35",
                         "axes.edgecolor":"#8997A2","axes.labelcolor":"#26353F","axes.unicode_minus":True})
    rendered = [properties()]
    if (EXPT / "activity/model_card.json").exists(): rendered.append(activity())
    if (EXPT / "expansion/summary.json").exists(): rendered.append(scaffold_coverage())
    overlay = EXPT / "docking/redock_overlay.png"
    if overlay.exists():
        rendered.append(figure_entry(overlay, "동일한 단백질 좌표계에서 본 NN1 관측 자세와 재도킹 1위 자세. 판정은 3차원 중원자 RMSD를 사용했다.",
                        ["docking/redock.csv","docking/redock_overlay_points.csv","docking/gnina_protocol.json"]))
    if (EXPT / "selection/counts.csv").exists(): rendered.append(funnel())
    if (EXPT / "selection/finalists.csv").exists():
        rendered.extend([structures(), docking_scatter()])
    if (EXPT / "reinvent/summary.json").exists(): rendered.append(reinvent())
    if (EXPT / "reinvent/docking_summary.json").exists():
        rendered.append(reinvent_docking())
    rendered = [r for r in rendered if r]
    (OUT / "index.json").write_text(json.dumps(rendered, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print([r["file"] for r in rendered])


if __name__ == "__main__":
    main()
