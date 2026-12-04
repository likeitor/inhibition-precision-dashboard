import numpy as np, pandas as pd, plotly.express as px, plotly.graph_objects as go, streamlit as st

st.set_page_config(page_title="억제 통제 측정의 정밀도", layout="wide")
P = "data/processed/"
TASK_KO = {"flanker": "Flanker", "primeprobe": "Prime-Probe", "stroop": "Stroop", "gonogo": "Go/No-Go"}

import os
@st.cache_data
def load(stamp=None):
    return (pd.read_csv(P + "effects.csv.gz"), pd.read_csv(P + "precision.csv"),
            pd.read_csv(P + "splithalf.csv"), pd.read_csv(P + "icc.csv"))
eff, prec, split, icc = load(max(os.path.getmtime(P + f) for f in ["effects.csv.gz", "precision.csv", "splithalf.csv", "icc.csv"]))
eff["participant"] = eff["participant"].astype(str); prec["participant"] = prec["participant"].astype(str)

st.title("개인의 '억제 통제' 점수는 몇 번 측정해야 믿을 수 있을까?")
st.caption("EPIC 데이터셋(참가자 9명, 1인당 총 36회 세션·세션당 2개 과제, 과제별로는 약 18회·약 7,000시행) · 9명의 사례 연구이며 모집단 일반화는 불가합니다.")
# ---- 연구자 활용 가이드용 계산 (ICC 기반 Spearman-Brown 확장) ----
SCALE = {"flanker": 1000, "primeprobe": 1000, "stroop": 1000, "gonogo": 100}
UNIT = {"flanker": "ms", "primeprobe": "ms", "stroop": "ms", "gonogo": "%p"}
MEASURE = {"flanker": "간섭 효과(RT)", "primeprobe": "간섭 효과(RT)", "stroop": "간섭 효과(RT)", "gonogo": "false alarm율"}
def icc_row(tk):
    ef = "false_alarm_rate" if tk == "gonogo" else "rt_interference"
    return icc[(icc.task == tk) & (icc.effect == ef)].iloc[0]
def rel_n(i, n):
    """세션 n회 평균의 신뢰도: 단일 세션 ICC를 Spearman-Brown으로 확장."""
    return n * i / (1 + (n - 1) * i) if i > 0 else 0.0
def n_ceil(i, target):
    """목표 신뢰도에 필요한 최소 세션 수 = r(1-ICC)/(ICC(1-r)) 올림."""
    if i <= 0:
        return None
    return int(np.ceil(target * (1 - i) / (i * (1 - target)) - 1e-9))
def n_txt(i, target, cap=18):
    n = n_ceil(i, target)
    return f"{cap}회 초과" if (n is None or n > cap) else f"{max(n, 1)}회"

tabs = st.tabs(["① 질문과 요약", "② 시행 수와 신뢰도", "③ 사람 간 vs 세션 간", "④ Go/No-Go", "⑤ 연습 효과", "⑥ 과제 간 관계(참고)", "⑦ 연구자 활용 가이드", "⑧ 방법·한계·출처"])

with tabs[0]:
    st.markdown("""
**질문.** 간섭 효과(불일치 RT − 일치 RT)를 *한 사람*에 대해 안정적으로 재려면 시행이 몇 개 필요한가?
그리고 점수의 차이는 *사람 간 차이*인가, 같은 사람의 *날마다의 변동*인가?""")
    thr = st.slider("목표 신뢰도", 0.6, 0.95, 0.8, 0.05)
    def k_at(task, thr=0.8, col="r_sb"):
        """신뢰도가 thr에 처음 닿는 조건당 총 시행 수(두 절반 합 = 2k). 격자 사이는 선형 보간."""
        s = split[split.task == task].sort_values("k")
        k, r = s.k.values, s[col].values
        for i in range(1, len(k)):
            if r[i] >= thr > r[i - 1]:
                return int(round(2 * (k[i - 1] + (thr - r[i - 1]) / (r[i] - r[i - 1]) * (k[i] - k[i - 1]))))
        return None
    c = st.columns(3)
    for col, tk in zip(c, ["flanker", "primeprobe", "stroop"]):
        v, vl = k_at(tk, thr), k_at(tk, thr, "sb_lo")
        col.metric(f"{TASK_KO[tk]}: 필요한 조건당 총 시행", f"약 {v}개" if v else "—")
        col.caption(f"불확실성 하한까지 고려하면 약 {vl}개" if vl else "하한 기준은 이 격자에서 도달하지 않음")
    st.caption(f"신뢰도 {thr:.2f}에 도달하는 조건당 총 시행 수(두 절반 합계). 위 숫자는 300회 반복의 평균 기준이고, 작은 글씨는 2.5% 하한 기준입니다.")
    PER_SESSION = {"flanker": 200, "primeprobe": 192, "stroop": 144}  # 세션 1회당 조건당 시행 수
    st.caption("이 시행 수는 **서로 다른 날(세션)의 시행을 합친 값**입니다. 세션 1회의 조건당 시행은 Flanker 200, Prime-Probe 192, Stroop 144개이므로, 위 값은 대략 "
               + ", ".join(f"{TASK_KO[tk]} {k_at(tk, thr) / PER_SESSION[tk]:.1f}세션" for tk in PER_SESSION if k_at(tk, thr))
               + " 분량입니다. 같은 날에만 모은 시행의 신뢰도는 ③탭의 ICC가 보여주듯 이보다 낮을 수 있습니다.")
    st.info("신뢰도는 사람 간 순위를 얼마나 일관되게 재현하느냐(분할-절반, Spearman-Brown 보정)이며, 시행 수가 적을수록 급격히 낮아집니다.")
    st.success(f"**결론.** 한 세션의 점수만으로 개인을 해석하기는 이릅니다. 목표 신뢰도 {thr:.2f}에 필요한 세션 수(연습 효과 보정 전, 보수적 추정)는 "
               + ", ".join(f"{TASK_KO[tk]} {n_txt(icc_row(tk)['icc'], thr)}" for tk in TASK_KO)
               + "입니다. 9명 자료라 구간이 넓으므로, 이 값은 모집단 값이 아니라 설계 점검의 출발점입니다. 연구자가 이를 어떻게 쓰는지는 **⑦ 연구자 활용 가이드**에서 직접 계산해 볼 수 있습니다.")

with tabs[1]:
    task = st.selectbox("과제", ["flanker", "primeprobe", "stroop"], format_func=TASK_KO.get, key="t2")
    s = split[split.task == task]
    f = go.Figure()
    f.add_trace(go.Scatter(x=s.k, y=s.sb_hi, line=dict(width=0), showlegend=False))
    f.add_trace(go.Scatter(x=s.k, y=s.sb_lo, fill="tonexty", line=dict(width=0), name="2.5–97.5% 반복 범위"))
    f.add_trace(go.Scatter(x=s.k, y=s.r_sb, mode="lines+markers", name="평균 신뢰도"))
    f.add_hline(y=0.8, line_dash="dot")
    f.update_xaxes(type="log", title="조건당 시행 수 (절반당 k, 전체는 2k)"); f.update_yaxes(range=[-1.5, 1], title="신뢰도 (Spearman-Brown, 전체 2k 기준)")
    st.plotly_chart(f, use_container_width=True)
    st.caption("주의: 큰 k에서는 같은 시행 풀에서 반복 추출하므로 반복 간 독립성이 약해져 범위가 좁게 보일 수 있습니다.")
    p = prec[prec.task == task]
    fig = px.line(p, x="k", y="mean", color="participant", markers=True, log_x=True,
                  labels={"k": "조건당 시행 수", "mean": "간섭 효과 추정치 (ms)"})
    st.plotly_chart(fig, use_container_width=True)
    pk = st.select_slider("개인별 추정 불확실성 (조건당 시행 수)", sorted(p.k.unique()), value=40)
    q = p[p.k == pk].sort_values("participant")
    fig = go.Figure(go.Scatter(x=q.participant, y=q["mean"], mode="markers",
                               error_y=dict(type="data", symmetric=False, array=q.hi - q["mean"], arrayminus=q["mean"] - q.lo)))
    fig.update_layout(xaxis_title="참가자", yaxis_title="간섭 효과 (ms), 95% 범위")
    st.plotly_chart(fig, use_container_width=True)

with tabs[2]:
    st.markdown("세션별 간섭 효과의 **ICC(1)**: 1에 가까울수록 점수 차이가 '사람'에서, 0에 가까울수록 '날마다 변동'에서 옵니다. 막대는 참가자 부트스트랩 95% 구간.")
    d = icc.copy(); d["label"] = d.task.map(TASK_KO) + " · " + d.effect
    fig = go.Figure()
    fig.add_bar(x=d.label, y=d.icc, name="보정 전 (추세 포함)",
                error_y=dict(type="data", symmetric=False, array=d.hi - d.icc, arrayminus=d.icc - d.lo))
    fig.add_bar(x=d.label, y=d.icc_detr, name="보정 후 (연습 추세 제거)",
                error_y=dict(type="data", symmetric=False, array=d.hi_detr - d.icc_detr, arrayminus=d.icc_detr - d.lo_detr))
    fig.update_layout(barmode="group"); fig.update_yaxes(range=[0, 1], title="ICC(1)")
    st.plotly_chart(fig, use_container_width=True)
    st.markdown("**연습 효과를 고려했는가?** 사람별로 세션 번호에 대한 선형 추세를 뺀 뒤 ICC를 다시 구했습니다. "
                "보정 후 값이 오르면 세션 간 변동의 일부가 '연습에 따른 점수 변화'였다는 뜻입니다. "
                "(선형 추세만 제거했으므로 비선형 학습 곡선은 남을 수 있습니다.)")
    task = st.selectbox("과제", ["flanker", "primeprobe", "stroop", "gonogo"], format_func=TASK_KO.get, key="t3")
    ef = "false_alarm_rate" if task == "gonogo" else "rt_interference"
    e = eff[(eff.task == task) & (eff.effect == ef)].copy()
    e["v"] = e.value * (100 if ef == "false_alarm_rate" else 1000)
    st.plotly_chart(px.strip(e, x="participant", y="v", color="participant",
                             labels={"v": "false alarm (%)" if ef == "false_alarm_rate" else "간섭 효과 (ms)"}), use_container_width=True)
    st.caption("점 하나 = 한 세션. 사람 안의 퍼짐(세션 간)과 사람 사이의 차이를 한눈에 비교합니다.")

with tabs[3]:
    st.markdown("**Go/No-Go: 같은 과제인데 사람마다 '멈추는 능력'이 왜 이렇게 다를까?** "
                "No-Go 자극에서 잘못 누른 비율(false alarm)은 사람마다 14~59%로 크게 다릅니다.")
    g = eff[eff.task == "gonogo"].pivot_table(index=["participant", "session"], columns="effect", values="value").reset_index()
    pm = g.groupby("participant")[["false_alarm_rate", "go_rt", "miss_rate"]].mean().reset_index()
    pm["fa"] = pm.false_alarm_rate * 100; pm["rt"] = pm.go_rt * 1000
    c1, c2 = st.columns(2)
    c1.plotly_chart(px.bar(pm.sort_values("fa"), x="participant", y="fa", labels={"fa": "false alarm (%)", "participant": "참가자"},
                           title="참가자별 평균 false alarm").update_xaxes(type="category"), use_container_width=True)
    c2.plotly_chart(px.scatter(pm, x="rt", y="fa", text="participant", labels={"rt": "Go 평균 RT (ms)", "fa": "false alarm (%)"},
                               title="빠르게 누르는 사람일수록 더 못 멈출까? (사람 간)").update_traces(mode="markers+text", textposition="top center"), use_container_width=True)
    r_between = pm.fa.corr(pm.rt)
    st.markdown(f"사람 간 상관 r = **{r_between:.2f}** (n=9, 방향만 참고). 빠르게 반응하는 사람이 No-Go에서 더 자주 실패하는 경향 = 속도–정확도 교환 가능성.")
    rows = []
    for pid, x in g.groupby("participant"):
        rows.append(dict(참가자=pid, **{"세션 내 r(FA, Go RT)": round(x.false_alarm_rate.corr(x.go_rt), 2)}))
    rr = pd.DataFrame(rows)
    st.markdown("**같은 사람 안에서도 성립하는가?** 세션마다 Go RT가 빠른 날 false alarm이 늘었는지(사람별 상관):")
    st.plotly_chart(px.bar(rr, x="참가자", y="세션 내 r(FA, Go RT)", range_y=[-1, 1]).update_xaxes(type="category"), use_container_width=True)
    st.warning("사람 간 패턴은 음의 상관이지만, 같은 사람 안에서는 부호가 제각각입니다. "
               "즉 '사람마다 전략이 다르다'는 설명은 가능해도, '날마다 속도를 올리면 실수가 는다'는 설명은 이 자료로 뒷받침되지 않습니다. "
               "9명의 관찰이라 인과나 일반화는 주장하지 않습니다.")

with tabs[4]:
    st.caption("세션 번호에 따라 간섭 효과가 한쪽으로 흐르는지 눈으로 확인하는 탭입니다. 추세 검정과 보정은 하지 않고, 보정은 ③탭에서 사람별 선형 추세 제거로 합니다.")
    task = st.selectbox("과제", ["flanker", "primeprobe", "stroop"], format_func=TASK_KO.get, key="t4")
    e = eff[(eff.task == task) & (eff.effect == "rt_interference")].copy(); e["ms"] = e.value * 1000
    st.plotly_chart(px.line(e, x="session", y="ms", color="participant", labels={"ms": "간섭 효과 (ms)"}), use_container_width=True)
    g = e.groupby("session").ms.mean().reset_index()
    st.plotly_chart(px.line(g, x="session", y="ms", title="참가자 평균 (9명)"), use_container_width=True)

with tabs[5]:
    st.warning("n=9이므로 상관은 매우 불안정합니다. 참고용이며 결론에 사용하지 않습니다.")
    m = eff[eff.effect.isin(["rt_interference"]) | ((eff.task == "gonogo") & (eff.effect == "false_alarm_rate"))]
    w = m.groupby(["participant", "task"]).value.mean().unstack()
    st.plotly_chart(px.imshow(w.corr(), zmin=-1, zmax=1, text_auto=".2f", color_continuous_scale="RdBu_r"), use_container_width=True)

with tabs[6]:
    st.subheader("연구자 활용 가이드: 이 결과를 내 연구 설계에 어떻게 쓰나")
    st.markdown("이 자료(9명)로 모집단 값을 말할 수는 없습니다. 대신 **개인 점수를 쓰는 연구를 설계할 때 던질 질문과 계산 방식**은 그대로 쓸 수 있습니다. "
                "아래 세 장면에서 값을 바꿔 가며 확인하세요. 계산의 입력은 ③탭의 세션 간 ICC입니다.")
    gc1, gc2 = st.columns(2)
    g_thr = gc1.slider("목표 신뢰도", 0.6, 0.95, 0.8, 0.05, key="g_thr")
    adj = gc2.radio("연습 효과", ["보정 안 함(보수적)", "사람별 선형 추세 제거 후"], horizontal=True, key="g_adj")
    col_i, lo_col = ("icc", "lo") if adj.startswith("보정 안") else ("icc_detr", "lo_detr")

    st.markdown("#### 1) 과제별 권고: 사람당 몇 번(며칠) 재야 하나")
    rows = []
    for tk in TASK_KO:
        r = icc_row(tk); kv = k_at(tk, g_thr) if tk != "gonogo" else None
        rows.append({"과제 · 지표": f"{TASK_KO[tk]} · {MEASURE[tk]}",
                     "세션 1회 ICC (95% 구간)": f"{r['icc']:.2f} ({r['lo']:.2f}–{r['hi']:.2f})",
                     "필요 세션 수 (보정 전)": n_txt(r["icc"], g_thr),
                     "필요 세션 수 (추세 보정 후)": n_txt(r["icc_detr"], g_thr),
                     "구간 하한 기준 (보정 전)": n_txt(r["lo"], g_thr),
                     "필요 시행 수 (②탭, 날 합산)": f"약 {kv}개" if kv else "계산 안 함"})
    st.dataframe(pd.DataFrame(rows), hide_index=True, use_container_width=True)
    n_sel = {tk: n_ceil(icc_row(tk)[col_i], g_thr) for tk in TASK_KO}
    few = [TASK_KO[t] for t, n in n_sel.items() if n is not None and n <= 2]
    some = [TASK_KO[t] for t, n in n_sel.items() if n is not None and 3 <= n <= 6]
    many = [TASK_KO[t] for t, n in n_sel.items() if n is None or n > 6]
    msg = [f"지금 선택({adj}, 목표 {g_thr:.2f}) 기준:"]
    if few: msg.append(f"- **1~2회 측정으로 충분:** {', '.join(few)}")
    if some: msg.append(f"- **여러 날(3~6회) 평균이 필요:** {', '.join(some)}")
    if many: msg.append(f"- **7회 이상 필요, 개인 해석은 신중히(집단 수준 분석 우선):** {', '.join(many)}")
    st.markdown("\n".join(msg))
    st.caption("읽는 법: '시행 수'는 날을 섞어 뽑은 시행의 정밀도, '세션 수'는 날마다의 변동까지 반영한 값입니다. 두 기준이 다르면 더 엄격한 쪽(보통 세션 수)을 따르세요. "
               "구간 하한 기준은 9명 자료의 불확실성을 반영한 최악의 경우로, 필요 세션 수가 훨씬 커집니다.")

    st.markdown("#### 2) 측정 계획 시뮬레이터")
    pc1, pc2 = st.columns(2)
    ptask = pc1.selectbox("과제", list(TASK_KO), format_func=TASK_KO.get, key="g_task")
    n_s = pc2.slider("한 사람당 측정 세션 수 (서로 다른 날)", 1, 18, 3, key="g_n")
    r = icc_row(ptask); i_sel = r[col_i]
    rel, rel_lo = rel_n(i_sel, n_s), rel_n(r[lo_col], n_s)
    m = st.columns(3)
    m[0].metric(f"{n_s}회 평균 점수의 예상 신뢰도", f"{rel:.2f}", f"{rel - g_thr:+.2f} (목표 대비)")
    m[1].metric("구간 하한 기준 신뢰도", f"{rel_lo:.2f}", f"{rel_lo - g_thr:+.2f} (목표 대비)")
    m[2].metric("목표에 필요한 최소 세션 수", n_txt(i_sel, g_thr))
    if ptask in PER_SESSION:
        tot, kv = n_s * PER_SESSION[ptask], k_at(ptask, g_thr)
        st.caption(f"조건당 시행은 세션당 {PER_SESSION[ptask]}개 × {n_s}회 = {tot}개입니다. "
                   + (f"②탭의 시행 수 기준(날을 섞은 값)으로는 약 {kv}개가 필요해 이 계획은 {'충족' if tot >= kv else '미달'}입니다." if kv else "②탭 기준 시행 수는 이 격자에서 도달하지 않았습니다."))
    ns = np.arange(1, 19)
    f = go.Figure()
    f.add_trace(go.Scatter(x=ns, y=[rel_n(i_sel, n) for n in ns], mode="lines+markers", name="예상 신뢰도(점 추정)"))
    f.add_trace(go.Scatter(x=ns, y=[rel_n(r[lo_col], n) for n in ns], mode="lines", line=dict(dash="dash"), name="구간 하한 기준"))
    f.add_hline(y=g_thr, line_dash="dot", annotation_text="목표")
    f.add_vline(x=n_s, line_dash="dot")
    f.update_xaxes(title="측정 세션 수 (날)", dtick=1); f.update_yaxes(range=[0, 1], title="평균 점수의 신뢰도")
    st.plotly_chart(f, use_container_width=True)
    st.caption("가정: 세션들이 서로 바꿔 쓸 수 있고(교환 가능), 세션 간 변동이 비슷하다. 단일 세션 ICC(1)에 Spearman-Brown 공식 n·ICC/(1+(n-1)·ICC)을 적용했습니다. "
               "추세 보정 후 값은 세션이 충분해야 사람별 추세를 추정할 수 있어 낙관적일 수 있습니다.")

    st.markdown("#### 3) 연구 목적별 활용")
    goal = st.radio("연구 목적", ["개인차 연구: 과제 간 상관을 보고 싶다", "변화 추적: 개입 전후 점수를 비교하고 싶다"], horizontal=True, key="g_goal")
    if goal.startswith("개인차"):
        a, b, c = st.columns(3)
        ta = a.selectbox("과제 A", list(TASK_KO), format_func=TASK_KO.get, index=0, key="g_a")
        tb = b.selectbox("과제 B", list(TASK_KO), format_func=TASK_KO.get, index=2, key="g_b")
        true_r = c.slider("두 능력의 실제 상관 (가정)", 0.1, 0.9, 0.5, 0.1, key="g_true")
        n_c = st.slider("과제당 측정 세션 수", 1, 18, 3, key="g_nc")
        if ta == tb:
            st.warning("서로 다른 두 과제를 고르세요.")
        else:
            ia, ib = icc_row(ta)[col_i], icc_row(tb)[col_i]
            ra, rb = rel_n(ia, n_c), rel_n(ib, n_c)
            exp = lambda n: true_r * np.sqrt(rel_n(ia, n) * rel_n(ib, n))
            mm = st.columns(3)
            mm[0].metric(f"{TASK_KO[ta]} 신뢰도", f"{ra:.2f}")
            mm[1].metric(f"{TASK_KO[tb]} 신뢰도", f"{rb:.2f}")
            mm[2].metric("관찰되는 상관의 기댓값", f"{exp(n_c):.2f}", f"{exp(n_c) - true_r:+.2f} (실제 상관 대비)")
            f = go.Figure(go.Scatter(x=ns, y=[exp(n) for n in ns], mode="lines+markers", name="관찰 상관 기댓값"))
            f.add_hline(y=true_r, line_dash="dot", annotation_text="실제 상관")
            f.add_vline(x=n_c, line_dash="dot")
            f.update_xaxes(title="과제당 측정 세션 수", dtick=1); f.update_yaxes(range=[0, 1], title="관찰되는 상관")
            st.plotly_chart(f, use_container_width=True)
            st.markdown(f"두 과제의 실제 상관이 {true_r:.1f}여도 각 과제를 1회씩만 재면 관찰 상관은 평균 **{exp(1):.2f}**, {n_c}회 평균을 쓰면 **{exp(n_c):.2f}**로 나옵니다. "
                        "신뢰도가 낮은 측정은 상관을 약하게 보이게 하므로(감쇠), 과제 간 관계가 약하다는 결과는 '관계가 없다'가 아니라 '측정이 부족했다'일 수 있습니다.")
            st.caption("관찰 상관 ≈ 실제 상관 × √(신뢰도A × 신뢰도B). 표본 수에 따른 오차는 별개이며, 이 9명 자료로는 과제 간 상관을 검정할 수 없습니다(⑥탭).")
    else:
        a, b = st.columns(2)
        tc = a.selectbox("과제", list(TASK_KO), format_func=TASK_KO.get, key="g_c")
        n_p = b.slider("전·후 각 시기의 측정 세션 수", 1, 18, 3, key="g_np")
        rc = icc_row(tc); sc, u = SCALE[tc], UNIT[tc]
        ef = "false_alarm_rate" if tc == "gonogo" else "rt_interference"
        level = eff[(eff.task == tc) & (eff.effect == ef)].value.mean() * sc
        mdc = lambda n: 1.96 * np.sqrt(2 / n) * rc["within_sd"] * sc
        mm = st.columns(3)
        mm[0].metric(f"탐지 가능한 최소 변화 (각 {n_p}회 평균)", f"{mdc(n_p):.0f} {u}")
        mm[1].metric("평균 점수 수준", f"{level:.0f} {u}")
        mm[2].metric("필요한 변화 / 평균 수준", f"{mdc(n_p) / level * 100:.0f}%")
        f = go.Figure(go.Scatter(x=ns, y=[mdc(n) for n in ns], mode="lines+markers", name="최소 탐지 변화(95%)"))
        f.add_hline(y=level, line_dash="dot", annotation_text="평균 점수 수준")
        f.add_vline(x=n_p, line_dash="dot")
        f.update_xaxes(title="전·후 각 시기의 측정 세션 수", dtick=1); f.update_yaxes(title=f"변화량 ({u})")
        st.plotly_chart(f, use_container_width=True)
        st.markdown(f"{TASK_KO[tc]}를 전·후 한 세션씩만 비교하면 **{mdc(1):.0f} {u} 이상** 변해야 날마다의 변동과 구분됩니다(평균 점수 수준 {level:.0f} {u}). "
                    f"각 시기를 {n_p}회 평균하면 기준이 {mdc(n_p):.0f} {u}로 내려갑니다. 개입 효과가 이보다 작을 것으로 예상되면 측정 횟수를 늘려야 합니다.")
        st.caption("최소 탐지 변화 = 1.96 × √(2/n) × 세션 내 SD. 세션 내 SD는 연습 추세를 포함해 계산했으므로 보수적입니다. 전후 변화에는 연습 효과가 섞이므로 대조군이 필요합니다.")

    st.warning("**이 자료로 말할 수 있는 것:** 세션 1회 점수의 신뢰도가 과제마다 다르고, 연습 추세가 일부 변동을 만든다는 것, 그리고 그에 따라 필요한 측정 횟수를 어떻게 계산하는지. "
               "**말할 수 없는 것:** 9명 밖의 사람에게 같은 숫자가 적용되는지, 어떤 과제가 '더 좋은 억제 측정'인지. 구간이 넓어 과제 간 순위는 단정하지 않습니다.")

with tabs[7]:
    st.markdown("""
### 데이터
EPIC "Precise Individual Measures of Inhibitory Control" (OSF: jk9nb). 참가자 9명, 1인당 총 36일(회) 세션(세션마다 4개 과제 중 2개 수행, 과제별로는 약 18회·1인당 약 7,000시행), 과제는 Flanker·Go/No-Go·Prime-Probe·Stroop·단순 RT. 설문 자료는 비공개.

### 전처리
- RT는 **정답 시행**만, **0.15–3.0초** 범위만 사용. 정확도는 RT 구간과 무관하게 계산.
- 간섭 효과 = 불일치 평균 RT − 일치 평균 RT. Stroop은 중립 조건 비교도 계산.
- Go/No-Go: false alarm = No-Go에서 반응한 비율, Go RT = Go 정답 시행의 평균 RT.

### 분석 방법
- **신뢰도(②탭):** 사람별로 세션을 합친 시행에서 조건당 2k개를 무작위 추출해 둘로 나눠 간섭 효과를 구하고, 9명 간 상관을 300회 반복 평균(Spearman-Brown 보정). 그래프의 가로축 k는 절반당 시행 수이며, 보정된 신뢰도는 두 절반을 합친 2k 기준입니다. ①탭의 '필요한 조건당 총 시행'은 이 2k 값입니다. 0.8은 개인 수준 해석에 흔히 쓰는 관례적 기준이며, 슬라이더로 바꿀 수 있습니다.
- **ICC(③탭):** 세션 수준 효과로 비균형 ICC(1)을 구하고 참가자 부트스트랩(500회)으로 95% 구간 추정.
- **연습 효과 보정(③탭):** 사람별로 세션 번호에 대한 선형 추세를 제거한 뒤 ICC 재계산. 비선형 학습은 남을 수 있음.
- **Go/No-Go(④탭):** 사람 간 상관(평균값 간)과 사람 내 상관(세션 간)을 따로 계산.
- **연구자 활용 가이드(⑦탭):** 세션 n회 평균의 신뢰도 = n·ICC/(1+(n−1)·ICC)(Spearman-Brown), 필요 세션 수 = r(1−ICC)/(ICC(1−r)). 과제 간 관찰 상관 ≈ 실제 상관 × √(신뢰도A×신뢰도B). 최소 탐지 변화(95%) = 1.96×√(2/n)×세션 내 SD. 세션이 서로 바꿔 쓸 수 있고 변동이 비슷하다는 가정입니다.

### 한계
- **9명의 사례 연구이며 모집단 일반화는 불가합니다.** 신뢰구간이 넓은 값은 방향만 참고하세요.
- 한 사람 안의 시행은 독립이 아니므로 시행 수로 p값을 계산하지 않았습니다.
- 큰 시행 수(k≥640)에서는 같은 시행 풀에서 반복 추출해 반복 간 독립성이 약합니다.
- 사람 간 상관은 사람 내 과정을 뜻하지 않습니다(④탭).
- 과제 간 상관(⑥탭)은 n=9라 참고용입니다.
- ⑦탭의 필요 세션 수는 9명의 ICC에서 나온 추정이라 구간이 넓습니다. 구간 하한 기준을 함께 보세요.

### 출처
EPIC dataset, OSF (https://osf.io/jk9nb). 데이터 라이선스와 인용 방식은 원 저장소의 안내를 따르세요.

논문: Lee, Smith, Hauenstein, Dworetsky, Kraus, Dorn, Nee & Gratton (2025). Precise individual measures of inhibitory control. Nature Human Behaviour. DOI: 10.1038/s41562-025-02198-2
""")
