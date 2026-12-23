import React, { useEffect, useMemo, useState } from 'react';
import {
  Activity,
  AlertCircle,
  Database,
  Eye,
  Loader2,
  Microscope,
  PanelLeftClose,
  PanelLeftOpen,
  Play,
  Timer,
  Zap,
} from 'lucide-react';
import { HemoCell3DViewer } from './components/HemoCell3DViewer';
import { HemoCellCharts } from './components/HemoCellCharts';
import { detectInitialLang, TRANSLATIONS, type Lang } from './i18n';
import type {
  FluidFieldId,
  HemoFrameData,
  HemoSimMetrics,
  HemoSimParams,
  HemoSimResponse,
  PaletteId,
  RbcFieldId,
  ScenarioMode,
} from './types';

const DEFAULT_PARAMS: HemoSimParams = {
  scenario: 'micro_aneurysm_stasis',
  vessel_diameter_um: 18.0,
  hematocrit_pct: 22,
  pressure_grad_kpa_mm: 2.4,
  rbc_stiffness_scale: 1.0,
  stenosis_pct: 35,
};

function makeCachedResp(m: HemoSimMetrics): HemoSimResponse {
  return {
    status: 'ok',
    cached: true,
    backend: 'cloudflare-kv-cache',
    case_key: m.case_key,
    metrics: m,
    urls: {
      metrics: `/api/results/${m.case_key}/metrics.json`,
      bundles: [
        `/api/results/${m.case_key}/bundle_0.json`,
        `/api/results/${m.case_key}/bundle_1.json`,
        `/api/results/${m.case_key}/bundle_2.json`,
        `/api/results/${m.case_key}/bundle_3.json`,
      ],
    },
  };
}

export const App: React.FC = () => {
  const [lang, setLang] = useState<Lang>(detectInitialLang);
  const [sidebarOpen, setSidebarOpen] = useState(true);
  const [params, setParams] = useState<HemoSimParams>(DEFAULT_PARAMS);

  const [rbcField, setRbcField] = useState<RbcFieldId>('Force_pN');
  const [fluidField, setFluidField] = useState<FluidFieldId>('Shear_s');
  const [palette, setPalette] = useState<PaletteId>('blood');
  const [showRbcs, setShowRbcs] = useState(true);
  const [showPlts, setShowPlts] = useState(true);
  const [showVessel, setShowVessel] = useState(true);
  const [wallOpacity, setWallOpacity] = useState(0.28);
  const [cutaway, setCutaway] = useState(true);
  const [showThrombus, setShowThrombus] = useState(true);
  const [showLong, setShowLong] = useState(true);
  const [showStreams, setShowStreams] = useState(true);
  const [showEdges, setShowEdges] = useState(false);

  const [result, setResult] = useState<HemoSimResponse | null>(null);
  const [frames, setFrames] = useState<HemoFrameData[]>([]);
  const [framesLoading, setFramesLoading] = useState(false);
  const [activeFrame, setActiveFrame] = useState(4);
  const [playing, setPlaying] = useState(true);
  const [speed, setSpeed] = useState(1);

  const [cachedList, setCachedList] = useState<HemoSimMetrics[]>([]);
  const [solving, setSolving] = useState(false);
  const [error, setError] = useState('');

  const t = TRANSLATIONS[lang];

  const est = useMemo(() => {
    const mu = 1.13e-3; // Pa*s plasma
    const r = 0.5 * params.vessel_diameter_um * 1e-6;
    const dpdx = params.pressure_grad_kpa_mm * 1e6;
    const uPoisMms = ((dpdx * r * r) / (4 * mu)) * 1000;
    const shearBase = (2 * (uPoisMms * 1e-3)) / r;
    const throatBoost = 1 / Math.max(0.22, (1 - params.stenosis_pct / 100) ** 2.2);
    return { uPoisMms, shearEst: shearBase * throatBoost };
  }, [params]);

  useEffect(() => {
    document.title = t.pageTitle;
    document.documentElement.lang = lang === 'zh' ? 'zh-CN' : 'en';
    try {
      localStorage.setItem('hemocell_lang', lang);
    } catch {}
  }, [lang, t.pageTitle]);

  useEffect(() => {
    if (!result?.urls?.bundles?.length) return;
    let cancelled = false;
    setFramesLoading(true);
    (async () => {
      try {
        const resps = await Promise.all(
          result.urls.bundles.map(async (u) => {
            const r = await fetch(u);
            if (!r.ok) throw new Error(`Failed loading ${u}`);
            return (await r.json()) as { frames: HemoFrameData[] };
          })
        );
        if (cancelled) return;
        const merged = resps.flatMap((x) => x.frames).sort((a, b) => a.idx - b.idx);
        setFrames(merged);
        setActiveFrame(Math.min(4, Math.max(0, merged.length - 1)));
      } catch (e) {
        if (!cancelled) setError((e as Error).message);
      } finally {
        if (!cancelled) setFramesLoading(false);
      }
    })();
    return () => {
      cancelled = true;
    };
  }, [result?.case_key]);

  useEffect(() => {
    (async () => {
      try {
        const res = await fetch('/api/cases');
        if (!res.ok) return;
        const d = (await res.json()) as { cases?: HemoSimMetrics[] };
        const list = d.cases ?? [];
        setCachedList(list);
        if (list.length > 0) {
          setParams(list[0].params);
          setResult(makeCachedResp(list[0]));
        }
      } catch {}
    })();
  }, []);

  useEffect(() => {
    if (!playing || frames.length <= 1) return;
    const ms = Math.max(70, Math.round(180 / speed));
    const id = window.setInterval(() => {
      setActiveFrame((prev) => (prev + 1) % frames.length);
    }, ms);
    return () => window.clearInterval(id);
  }, [playing, frames.length, speed]);

  const handleSimulate = async () => {
    setSolving(true);
    setError('');
    try {
      const res = await fetch('/api/simulate', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify(params),
      });
      const data = (await res.json()) as HemoSimResponse & { error?: string };
      if (!res.ok) throw new Error(data.error || `Error ${res.status}`);
      setResult(data);
      setParams(data.metrics.params);
      const cr = await fetch('/api/cases');
      if (cr.ok) {
        const cd = (await cr.json()) as { cases?: HemoSimMetrics[] };
        setCachedList(cd.cases ?? []);
      }
    } catch (e) {
      setError((e as Error).message);
    } finally {
      setSolving(false);
    }
  };

  const k = result?.metrics.kpis;
  const tm = result?.metrics.timing_sec;

  const PRESETS: Array<{ label: string; p: HemoSimParams }> = [
    {
      label: '🎛️ 错列双微柱 DLD 血细胞分选芯片 (红细胞蛇行侧移 · D=22 µm)',
      p: { scenario: 'dual_pillar_microfilter', vessel_diameter_um: 22.0, hematocrit_pct: 22, pressure_grad_kpa_mm: 2.6, rbc_stiffness_scale: 1.0, stenosis_pct: 52 },
    },
    {
      label: '⏳ 双叶哑铃型微动脉瘤 (双腔血小板级联淤滞 · D=18 µm)',
      p: { scenario: 'bilobed_micro_aneurysm', vessel_diameter_um: 18.0, hematocrit_pct: 22, pressure_grad_kpa_mm: 2.4, rbc_stiffness_scale: 1.0, stenosis_pct: 56 },
    },
    {
      label: '🔱 毛细血管微柱分流劈裂 (红细胞骑跨与血浆撇取 · D=22 µm)',
      p: { scenario: 'bifurcating_capillary_pinch', vessel_diameter_um: 22.0, hematocrit_pct: 22, pressure_grad_kpa_mm: 2.6, rbc_stiffness_scale: 1.0, stenosis_pct: 48 },
    },
    {
      label: '📿 串珠样周期微动脉窄扩 (红细胞循环挤压恢复 · D=20 µm)',
      p: { scenario: 'beaded_fmd_microvessel', vessel_diameter_um: 20.0, hematocrit_pct: 22, pressure_grad_kpa_mm: 2.5, rbc_stiffness_scale: 1.0, stenosis_pct: 52 },
    },
    {
      label: '📐 微流控后向台阶突扩回流涡 (台阶后血小板捕获 · D=22 µm)',
      p: { scenario: 'backward_step_recirc', vessel_diameter_um: 22.0, hematocrit_pct: 22, pressure_grad_kpa_mm: 2.4, rbc_stiffness_scale: 1.0, stenosis_pct: 42 },
    },
    {
      label: '🌀 三维立体螺旋微动脉盘管 (空间螺旋 Dean 涡 · D=20 µm)',
      p: { scenario: 'spiral_micro_coil', vessel_diameter_um: 20.0, hematocrit_pct: 22, pressure_grad_kpa_mm: 2.6, rbc_stiffness_scale: 1.0, stenosis_pct: 24 },
    },
    {
      label: '🦋🦋 串联双微静脉瓣膜级联涡室 (双瓣狭缝 + 瓣间血小板滞留)',
      p: { scenario: 'double_venular_valve', vessel_diameter_um: 22.0, hematocrit_pct: 22, pressure_grad_kpa_mm: 2.6, rbc_stiffness_scale: 1.0, stenosis_pct: 42 },
    },
    {
      label: '🌋 破裂微斑块深溃疡坑 (近端狭窄 + 远端溃疡涡血小板捕获)',
      p: { scenario: 'eccentric_plaque_ulcer', vessel_diameter_um: 20.0, hematocrit_pct: 22, pressure_grad_kpa_mm: 2.4, rbc_stiffness_scale: 1.0, stenosis_pct: 40 },
    },
    {
      label: '🎈 360° 梭形微动脉瘤膨大囊 (外周低剪切环 · 核心红细胞射流)',
      p: { scenario: 'fusiform_micro_aneurysm', vessel_diameter_um: 16.0, hematocrit_pct: 22, pressure_grad_kpa_mm: 2.2, rbc_stiffness_scale: 1.0, stenosis_pct: 42 },
    },
    {
      label: '🦋 微静脉双叶瓣膜狭缝射流 (瓣口挤压 + 瓣后血小板涡)',
      p: { scenario: 'venular_micro_valve', vessel_diameter_um: 20.0, hematocrit_pct: 22, pressure_grad_kpa_mm: 2.8, rbc_stiffness_scale: 1.0, stenosis_pct: 46 },
    },
    {
      label: '🔥 急性微动脉平滑肌痉挛缩窄 (长段 42% 缩窄 · 强形变)',
      p: { scenario: 'vasospasm_focal', vessel_diameter_um: 22.0, hematocrit_pct: 20, pressure_grad_kpa_mm: 3.2, rbc_stiffness_scale: 1.0, stenosis_pct: 42 },
    },
    {
      label: '〰️ 迂曲微动脉离心偏移 & 外壁血小板边集 (D=20 µm)',
      p: { scenario: 'curved_arteriole_dean', vessel_diameter_um: 20.0, hematocrit_pct: 22, pressure_grad_kpa_mm: 2.6, rbc_stiffness_scale: 1.0, stenosis_pct: 22 },
    },
    {
      label: '🐍 微血管交替双血栓 S 型绕流 (上下双血栓 · 双峰剪切)',
      p: { scenario: 'tandem_micro_thrombi', vessel_diameter_um: 22.0, hematocrit_pct: 20, pressure_grad_kpa_mm: 3.0, rbc_stiffness_scale: 1.0, stenosis_pct: 36 },
    },
    {
      label: '🩸 真性红细胞增多症 32% 超高 Hct 淤滞 (慢流高黏)',
      p: { scenario: 'polycythemia_sludge', vessel_diameter_um: 20.0, hematocrit_pct: 32, pressure_grad_kpa_mm: 1.4, rbc_stiffness_scale: 1.6, stenosis_pct: 15 },
    },
    {
      label: '⚙️ 微血管支架梁尾涡与支架内血栓 (双环支架 · D=22 µm)',
      p: { scenario: 'stent_strut_thrombus', vessel_diameter_um: 22.0, hematocrit_pct: 22, pressure_grad_kpa_mm: 2.6, rbc_stiffness_scale: 1.0, stenosis_pct: 48 },
    },
    {
      label: '🌪️ 向心性 360° 沙漏狭窄溶血射流 (Venturi 45% 直径缩窄)',
      p: { scenario: 'concentric_venturi_hemolysis', vessel_diameter_um: 22.0, hematocrit_pct: 20, pressure_grad_kpa_mm: 3.2, rbc_stiffness_scale: 0.9, stenosis_pct: 45 },
    },
    {
      label: '🦟 疟原虫硬化红细胞微栓塞高黏淤滞 (4.8× 刚度 · Hct 26%)',
      p: { scenario: 'malaria_microembolism', vessel_diameter_um: 16.0, hematocrit_pct: 26, pressure_grad_kpa_mm: 2.5, rbc_stiffness_scale: 4.8, stenosis_pct: 24 },
    },
    {
      label: '🫧 囊状微动脉瘤涡流与瘤顶淤滞血栓 (3D 囊袋回流 · D=18 µm)',
      p: { scenario: 'micro_aneurysm_stasis', vessel_diameter_um: 18.0, hematocrit_pct: 22, pressure_grad_kpa_mm: 2.4, rbc_stiffness_scale: 1.0, stenosis_pct: 35 },
    },
    {
      label: '🩸 微血管壁面血栓狭窄 (42% 阻塞 · vWF 高剪切激活)',
      p: { scenario: 'stenosis_thrombus', vessel_diameter_um: 22.0, hematocrit_pct: 22, pressure_grad_kpa_mm: 2.4, rbc_stiffness_scale: 1.0, stenosis_pct: 42 },
    },
    {
      label: '🟡 微动脉血小板边集与无细胞层 (D=22 µm · Hct 24%)',
      p: { scenario: 'arteriole_margination', vessel_diameter_um: 22.0, hematocrit_pct: 24, pressure_grad_kpa_mm: 1.8, rbc_stiffness_scale: 1.0, stenosis_pct: 0 },
    },
    {
      label: '🪂 毛细血管单列降落伞形变 (D=12 µm · Parachute RBC)',
      p: { scenario: 'capillary_parachute', vessel_diameter_um: 12.0, hematocrit_pct: 16, pressure_grad_kpa_mm: 2.2, rbc_stiffness_scale: 0.85, stenosis_pct: 0 },
    },
    {
      label: '🪨 硬化/镰状红细胞高阻滞流 (5× 膜刚度 · 28% 狭窄)',
      p: { scenario: 'sickle_stiff_rbc', vessel_diameter_um: 18.0, hematocrit_pct: 22, pressure_grad_kpa_mm: 2.2, rbc_stiffness_scale: 5.0, stenosis_pct: 28 },
    },
  ];

  return (
    <div className={`app-layout ${sidebarOpen ? '' : 'sidebar-collapsed'}`}>
      <aside className="sidebar">
        <div className="brand">
          <div className="brand-top">
            <div className="brand-badge">{t.badge}</div>
            <div className="lang-switch">
              <button type="button" className={lang === 'zh' ? 'active' : ''} onClick={() => setLang('zh')}>中文</button>
              <button type="button" className={lang === 'en' ? 'active' : ''} onClick={() => setLang('en')}>EN</button>
            </div>
          </div>
          <h1>{t.title}</h1>
          <p>{t.subtitle}</p>
        </div>

        <section className="panel-section">
          <div className="section-title"><Microscope size={14} /> {t.sectionInput}</div>

          <div>
            <span className="sub-label">{t.presetsTitle}</span>
            <div className="preset-grid">
              {PRESETS.map((item) => (
                <button key={item.label} type="button" className="chip-preset" onClick={() => setParams(item.p)}>
                  {item.label}
                </button>
              ))}
            </div>
          </div>

          <label className="select-row">
            <span>{t.scenarioLabel}</span>
            <select
              value={params.scenario}
              onChange={(e) => setParams({ ...params, scenario: e.target.value as ScenarioMode })}
            >
              <option value="micro_aneurysm_stasis">{t.scenAneurysm}</option>
              <option value="stent_strut_thrombus">{t.scenStent}</option>
              <option value="concentric_venturi_hemolysis">{t.scenVenturi}</option>
              <option value="malaria_microembolism">{t.scenMalaria}</option>
              <option value="tandem_micro_thrombi">{t.scenTandem}</option>
              <option value="polycythemia_sludge">{t.scenPolycyth}</option>
              <option value="vasospasm_focal">{t.scenVasospasm}</option>
              <option value="curved_arteriole_dean">{t.scenCurved}</option>
              <option value="fusiform_micro_aneurysm">{t.scenFusiformAn}</option>
              <option value="venular_micro_valve">{t.scenMicroValve}</option>
              <option value="double_venular_valve">{t.scenDualValve}</option>
              <option value="eccentric_plaque_ulcer">{t.scenPlaqueUlcer}</option>
              <option value="backward_step_recirc">{t.scenBackStep}</option>
              <option value="spiral_micro_coil">{t.scenSpiralCoil}</option>
              <option value="bifurcating_capillary_pinch">{t.scenBifurcPinch}</option>
              <option value="beaded_fmd_microvessel">{t.scenBeadedFmd}</option>
              <option value="dual_pillar_microfilter">{t.scenDldFilter}</option>
              <option value="bilobed_micro_aneurysm">{t.scenBilobedMicro}</option>
              <option value="stenosis_thrombus">{t.scenThrombus}</option>
              <option value="arteriole_margination">{t.scenMargination}</option>
              <option value="capillary_parachute">{t.scenParachute}</option>
              <option value="sickle_stiff_rbc">{t.scenSickle}</option>
            </select>
          </label>

          <label className="input-row">
            <div className="input-head">
              <span>{t.diameter}</span>
              <input type="number" min={10} max={26} step={1} value={params.vessel_diameter_um} onChange={(e) => setParams({ ...params, vessel_diameter_um: Number(e.target.value) })} />
            </div>
            <input type="range" min={10} max={26} step={1} value={params.vessel_diameter_um} onChange={(e) => setParams({ ...params, vessel_diameter_um: Number(e.target.value) })} />
          </label>

          <label className="input-row">
            <div className="input-head">
              <span>{t.hct}</span>
              <input type="number" min={8} max={32} step={2} value={params.hematocrit_pct} onChange={(e) => setParams({ ...params, hematocrit_pct: Number(e.target.value) })} />
            </div>
            <input type="range" min={8} max={32} step={2} value={params.hematocrit_pct} onChange={(e) => setParams({ ...params, hematocrit_pct: Number(e.target.value) })} />
          </label>

          <label className="input-row">
            <div className="input-head">
              <span>{t.dpdx}</span>
              <input type="number" min={0.6} max={6.0} step={0.2} value={params.pressure_grad_kpa_mm} onChange={(e) => setParams({ ...params, pressure_grad_kpa_mm: Number(e.target.value) })} />
            </div>
            <input type="range" min={0.6} max={6.0} step={0.2} value={params.pressure_grad_kpa_mm} onChange={(e) => setParams({ ...params, pressure_grad_kpa_mm: Number(e.target.value) })} />
          </label>

          <label className="input-row">
            <div className="input-head">
              <span>{t.stiffness}</span>
              <input type="number" min={0.5} max={6.0} step={0.25} value={params.rbc_stiffness_scale} onChange={(e) => setParams({ ...params, rbc_stiffness_scale: Number(e.target.value) })} />
            </div>
            <input type="range" min={0.5} max={6.0} step={0.25} value={params.rbc_stiffness_scale} onChange={(e) => setParams({ ...params, rbc_stiffness_scale: Number(e.target.value) })} />
          </label>

          <label className="input-row">
            <div className="input-head">
              <span>{t.stenosis}</span>
              <input type="number" min={0} max={55} step={5} value={params.stenosis_pct} onChange={(e) => setParams({ ...params, stenosis_pct: Number(e.target.value) })} />
            </div>
            <input type="range" min={0} max={55} step={5} value={params.stenosis_pct} onChange={(e) => setParams({ ...params, stenosis_pct: Number(e.target.value) })} />
          </label>

          <div className="live-est-card">
            <span>{t.estPois}: <strong>{est.uPoisMms.toFixed(1)} mm/s</strong></span>
            <span>{t.estShear}: <strong>{Math.round(est.shearEst)} s⁻¹</strong></span>
          </div>

          <button type="button" className="run-btn" disabled={solving} onClick={handleSimulate}>
            {solving ? <Loader2 size={15} className="spin" /> : <Play size={15} />}
            {solving ? t.runningBtn : t.runBtn}
          </button>

          {error && (
            <div className="error-banner">
              <AlertCircle size={14} style={{ flexShrink: 0, marginTop: 1 }} />
              <span>{error}</span>
            </div>
          )}
        </section>

        <section className="panel-section">
          <div className="section-title"><Eye size={14} /> {t.sectionDisplay}</div>

          <label className="select-row">
            <span>{t.rbcFieldLabel}</span>
            <select value={rbcField} onChange={(e) => setRbcField(e.target.value as RbcFieldId)}>
              <option value="Force_pN">{t.rbcForce}</option>
              <option value="Velocity_mms">{t.rbcVel}</option>
              <option value="Deform_idx">{t.rbcDeform}</option>
            </select>
          </label>

          <label className="select-row">
            <span>{t.fluidFieldLabel}</span>
            <select value={fluidField} onChange={(e) => setFluidField(e.target.value as FluidFieldId)}>
              <option value="Shear_s">{t.fieldShear}</option>
              <option value="U_mms">{t.fieldU}</option>
              <option value="Vorticity_s">{t.fieldVort}</option>
            </select>
          </label>

          <label className="select-row">
            <span>{t.paletteLabel}</span>
            <select value={palette} onChange={(e) => setPalette(e.target.value as PaletteId)}>
              <option value="blood">Microvascular Plasma Heat</option>
              <option value="shear_vwf">vWF High-Shear Alert</option>
              <option value="viridis">Viridis Scientific</option>
              <option value="coolwarm">CoolWarm Divergence</option>
            </select>
          </label>

          <label className="input-row">
            <div className="input-head">
              <span>{t.wallOpacity}</span>
              <span>{Math.round(wallOpacity * 100)}%</span>
            </div>
            <input type="range" min={0.1} max={0.85} step={0.05} value={wallOpacity} onChange={(e) => setWallOpacity(Number(e.target.value))} />
          </label>

          <label className="check-row"><input type="checkbox" checked={showRbcs} onChange={(e) => setShowRbcs(e.target.checked)} /> {t.toggleRbcs}</label>
          <label className="check-row"><input type="checkbox" checked={showPlts} onChange={(e) => setShowPlts(e.target.checked)} /> {t.togglePlts}</label>
          <label className="check-row"><input type="checkbox" checked={showVessel} onChange={(e) => setShowVessel(e.target.checked)} /> {t.toggleVessel}</label>
          <label className="check-row"><input type="checkbox" checked={cutaway} onChange={(e) => setCutaway(e.target.checked)} /> {t.toggleCutaway}</label>
          <label className="check-row"><input type="checkbox" checked={showThrombus} onChange={(e) => setShowThrombus(e.target.checked)} /> {t.toggleThrombus}</label>
          <label className="check-row"><input type="checkbox" checked={showLong} onChange={(e) => setShowLong(e.target.checked)} /> {t.toggleLong}</label>
          <label className="check-row"><input type="checkbox" checked={showStreams} onChange={(e) => setShowStreams(e.target.checked)} /> {t.toggleStreams}</label>
          <label className="check-row"><input type="checkbox" checked={showEdges} onChange={(e) => setShowEdges(e.target.checked)} /> {t.toggleMesh}</label>
        </section>

        {cachedList.length > 0 && (
          <section className="panel-section">
            <div className="section-title"><Database size={14} /> {t.recentCases}</div>
            <div className="cache-list">
              {cachedList.map((c) => (
                <button
                  key={c.case_key}
                  type="button"
                  className={`cache-item ${result?.case_key === c.case_key ? 'active' : ''}`}
                  onClick={() => {
                    setParams(c.params);
                    setResult(makeCachedResp(c));
                  }}
                >
                  <span>{c.params.scenario} · D{c.params.vessel_diameter_um} · Sten{c.params.stenosis_pct}%</span>
                  <strong>{c.kpis.peak_shear_rate_s} s⁻¹</strong>
                </button>
              ))}
            </div>
          </section>
        )}
      </aside>

      <main className="main-stage">
        <header className="topbar">
          <div className="topbar-left">
            <button type="button" className="icon-btn" onClick={() => setSidebarOpen((s) => !s)}>
              {sidebarOpen ? <PanelLeftClose size={15} /> : <PanelLeftOpen size={15} />}
            </button>
            {result && (
              <>
                <span className={`pill-meta ${result.cached ? 'pill-ok' : 'pill-live'}`}>
                  <Zap size={12} /> {result.cached ? t.cachedTag : t.freshTag}
                </span>
                <span className="pill-meta">
                  <Activity size={12} /> {t.meshLabel}: {k?.lattice_grid} ({k?.n_rbcs} RBC + {k?.n_platelets} PLT)
                </span>
                {tm && (
                  <span className="pill-meta">
                    <Timer size={12} /> {t.solveTime}: {tm.total}s (HemoCell {tm.hemocell_3d}s)
                  </span>
                )}
              </>
            )}
          </div>
          <div style={{ fontSize: 11, color: 'var(--muted)' }}>
            {result?.metrics.solver || 'HemoCell 2.6 + Palabos D3Q19 LBM-IBM'}
          </div>
        </header>

        {k && (
          <div className="kpi-grid">
            <div className="kpi-card">
              <div className="kpi-label">{t.kpiShear}</div>
              <div className="kpi-val">{k.peak_shear_rate_s} s⁻¹</div>
              <div className="kpi-sub">vWF &gt;3000s⁻¹: {k.vwf_risk_pct}%</div>
            </div>
            <div className="kpi-card">
              <div className="kpi-label">{t.kpiVel}</div>
              <div className="kpi-val">{k.peak_velocity_mms} mm/s</div>
              <div className="kpi-sub">Mean {k.mean_velocity_mms} mm/s</div>
            </div>
            <div className="kpi-card">
              <div className="kpi-label">{t.kpiVisc}</div>
              <div className="kpi-val">{k.relative_viscosity}×</div>
              <div className="kpi-sub">Stiff {result?.metrics.params.rbc_stiffness_scale}× · Hct {result?.metrics.params.hematocrit_pct}%</div>
            </div>
            <div className="kpi-card">
              <div className="kpi-label">{t.kpiCfl}</div>
              <div className="kpi-val">{k.cfl_thickness_um} µm</div>
              <div className="kpi-sub">PLT Wall Marg: {k.plt_margination_pct}%</div>
            </div>
            <div className="kpi-card">
              <div className="kpi-label">{t.kpiDeform}</div>
              <div className="kpi-val">{k.mean_rbc_deform}</div>
              <div className="kpi-sub">Peak Force {k.peak_force_pn} pN</div>
            </div>
            <div className="kpi-card">
              <div className="kpi-label">{t.kpiCells}</div>
              <div className="kpi-val">{k.n_rbcs} / {k.n_platelets}</div>
              <div className="kpi-sub">D = {result?.metrics.params.vessel_diameter_um} µm · Sten {result?.metrics.params.stenosis_pct}%</div>
            </div>
          </div>
        )}

        <HemoCell3DViewer
          lang={lang}
          result={result}
          frames={frames}
          framesLoading={framesLoading}
          activeFrame={activeFrame}
          onChangeFrame={(idx) => {
            setPlaying(false);
            setActiveFrame(idx);
          }}
          playing={playing}
          onTogglePlay={() => setPlaying((p) => !p)}
          speed={speed}
          onChangeSpeed={setSpeed}
          rbcField={rbcField}
          fluidField={fluidField}
          palette={palette}
          showRbcs={showRbcs}
          showPlts={showPlts}
          showVessel={showVessel}
          wallOpacity={wallOpacity}
          cutaway={cutaway}
          onToggleCutaway={() => setCutaway((c) => !c)}
          showThrombus={showThrombus}
          showLong={showLong}
          showStreams={showStreams}
          showEdges={showEdges}
          solving={solving}
        />

        {result && (
          <HemoCellCharts
            lang={lang}
            metrics={result.metrics}
            activeFrame={activeFrame}
            totalFrames={Math.max(frames.length, 16)}
            onSelectFrame={(idx) => {
              setPlaying(false);
              setActiveFrame(idx);
            }}
          />
        )}
      </main>
    </div>
  );
};
