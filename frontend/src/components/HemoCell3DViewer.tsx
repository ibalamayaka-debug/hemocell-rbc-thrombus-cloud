import React, { useEffect, useRef, useState } from 'react';
import '@kitware/vtk.js/Rendering/Profiles/Geometry';
import vtkGenericRenderWindow from '@kitware/vtk.js/Rendering/Misc/GenericRenderWindow';
import vtkXMLPolyDataReader from '@kitware/vtk.js/IO/XML/XMLPolyDataReader';
import vtkPolyData from '@kitware/vtk.js/Common/DataModel/PolyData';
import vtkMapper from '@kitware/vtk.js/Rendering/Core/Mapper';
import vtkActor from '@kitware/vtk.js/Rendering/Core/Actor';
import vtkColorTransferFunction from '@kitware/vtk.js/Rendering/Core/ColorTransferFunction';
import { ColorMode, ScalarMode } from '@kitware/vtk.js/Rendering/Core/Mapper/Constants';
import { Compass, Layers, Pause, Play, Scissors, SkipBack, SkipForward } from 'lucide-react';
import { TRANSLATIONS, type Lang } from '../i18n';
import type {
  FluidFieldId,
  HemoFrameData,
  HemoSimResponse,
  PaletteId,
  RbcFieldId,
} from '../types';

interface Props {
  lang: Lang;
  result: HemoSimResponse | null;
  frames: HemoFrameData[];
  framesLoading: boolean;
  activeFrame: number;
  onChangeFrame: (idx: number) => void;
  playing: boolean;
  onTogglePlay: () => void;
  speed: number;
  onChangeSpeed: (spd: number) => void;
  rbcField: RbcFieldId;
  fluidField: FluidFieldId;
  palette: PaletteId;
  showRbcs: boolean;
  showPlts: boolean;
  showVessel: boolean;
  wallOpacity: number;
  cutaway: boolean;
  onToggleCutaway: () => void;
  showThrombus: boolean;
  showLong: boolean;
  showStreams: boolean;
  showEdges: boolean;
  solving: boolean;
}

type RGB = [number, number, number];
const RBC_BLOOD_STOPS: Array<[number, RGB]> = [
  [0.0, [148, 16, 36]],
  [0.35, [214, 30, 48]],
  [0.72, [242, 92, 42]],
  [0.92, [251, 191, 36]],
  [1.0, [255, 248, 200]],
];
const PLT_SHEAR_STOPS: Array<[number, RGB]> = [
  [0.0, [253, 224, 71]],
  [0.45, [249, 115, 22]],
  [0.78, [236, 72, 153]],
  [1.0, [255, 255, 255]],
];
const PLASMA_BLOOD_STOPS: Array<[number, RGB]> = [
  [0.0, [14, 24, 72]],
  [0.25, [12, 116, 154]],
  [0.52, [234, 88, 12]],
  [0.78, [239, 68, 68]],
  [0.94, [251, 191, 36]],
  [1.0, [255, 252, 220]],
];
const COOLWARM_STOPS: Array<[number, RGB]> = [
  [0.0, [48, 86, 200]],
  [0.25, [110, 168, 240]],
  [0.50, [225, 228, 234]],
  [0.75, [238, 130, 90]],
  [1.0, [185, 28, 28]],
];
const VIRIDIS_STOPS: Array<[number, RGB]> = [
  [0.0, [68, 1, 84]],
  [0.25, [59, 82, 139]],
  [0.50, [33, 145, 140]],
  [0.75, [94, 201, 98]],
  [1.0, [253, 231, 37]],
];

const PALETTE_CSS: Record<PaletteId, string> = {
  blood: 'linear-gradient(90deg, #0e1848 0%, #0c749a 25%, #ea580c 52%, #ef4444 78%, #fbbf24 94%, #fffcdc 100%)',
  shear_vwf: 'linear-gradient(90deg, #fde047 0%, #f97316 45%, #ec4899 78%, #ffffff 100%)',
  coolwarm: 'linear-gradient(90deg, #3056c8 0%, #6ea8f0 25%, #e1e4ea 50%, #ee825a 75%, #b91c1c 100%)',
  viridis: 'linear-gradient(90deg, #440154 0%, #3b528b 25%, #21918c 50%, #5ec962 75%, #fde725 100%)',
};
const RBC_CBAR_CSS = 'linear-gradient(90deg, #941024 0%, #d61e30 35%, #f25c2a 72%, #fbbf24 92%, #fff8c8 100%)';

function applyCtf(
  ctf: ReturnType<typeof vtkColorTransferFunction.newInstance>,
  stops: Array<[number, RGB]>,
  lo: number,
  hi: number
) {
  ctf.removeAllPoints();
  const span = Math.max(hi - lo, 1e-6);
  for (const [f, rgb] of stops) {
    ctf.addRGBPoint(lo + f * span, rgb[0] / 255, rgb[1] / 255, rgb[2] / 255);
  }
}

const TEXT_ENCODER = new TextEncoder();

function parseVtp(xmlStr: string) {
  if (!xmlStr || !xmlStr.trim() || /NumberOfPoints="0"/.test(xmlStr)) {
    return vtkPolyData.newInstance();
  }
  try {
    const reader = vtkXMLPolyDataReader.newInstance();
    const bytes = TEXT_ENCODER.encode(xmlStr);
    const buf = bytes.buffer.slice(bytes.byteOffset, bytes.byteOffset + bytes.byteLength);
    reader.parseAsArrayBuffer(buf);
    return reader.getOutputData(0) || vtkPolyData.newInstance();
  } catch (err) {
    console.warn('parseVtp failed:', err);
    return vtkPolyData.newInstance();
  }
}

function clipVesselFrontHalf(src: ReturnType<typeof vtkPolyData.newInstance>) {
  const pts = src?.getPoints?.();
  const polys = src?.getPolys?.();
  if (!pts || !polys) return src;
  const pArr = pts.getData();
  const conn = polys.getData();
  if (!pArr || !conn || conn.length === 0) return src;

  let zMin = Infinity, zMax = -Infinity;
  for (let i = 2; i < pArr.length; i += 3) {
    if (pArr[i] < zMin) zMin = pArr[i];
    if (pArr[i] > zMax) zMax = pArr[i];
  }
  const zMid = 0.5 * (zMin + zMax);

  const keep: number[] = [];
  let i = 0;
  while (i < conn.length) {
    const n = conn[i];
    if (n === 3) {
      const a = conn[i + 1], b = conn[i + 2], c = conn[i + 3];
      const zMean = (pArr[a * 3 + 2] + pArr[b * 3 + 2] + pArr[c * 3 + 2]) / 3;
      if (zMean <= zMid + 0.4) {
        keep.push(3, a, b, c);
      }
    }
    i += n + 1;
  }
  const out = vtkPolyData.newInstance();
  out.setPoints(pts);
  out.getPolys().setData(new Uint32Array(keep));
  const normals = src.getPointData().getNormals();
  if (normals) out.getPointData().setNormals(normals);
  return out;
}

export const HemoCell3DViewer: React.FC<Props> = ({
  lang,
  result,
  frames,
  framesLoading,
  activeFrame,
  onChangeFrame,
  playing,
  onTogglePlay,
  speed,
  onChangeSpeed,
  rbcField,
  fluidField,
  palette,
  showRbcs,
  showPlts,
  showVessel,
  wallOpacity,
  cutaway,
  onToggleCutaway,
  showThrombus,
  showLong,
  showStreams,
  showEdges,
  solving,
}) => {
  const t = TRANSLATIONS[lang];
  const hostRef = useRef<HTMLDivElement | null>(null);
  const grwRef = useRef<ReturnType<typeof vtkGenericRenderWindow.newInstance> | null>(null);

  const actorsRef = useRef<{
    rbcs: ReturnType<typeof vtkActor.newInstance>;
    rbcsMap: ReturnType<typeof vtkMapper.newInstance>;
    plts: ReturnType<typeof vtkActor.newInstance>;
    pltsMap: ReturnType<typeof vtkMapper.newInstance>;
    vessel: ReturnType<typeof vtkActor.newInstance>;
    vesselMap: ReturnType<typeof vtkMapper.newInstance>;
    thrombus: ReturnType<typeof vtkActor.newInstance>;
    thrombusMap: ReturnType<typeof vtkMapper.newInstance>;
    sliceLong: ReturnType<typeof vtkActor.newInstance>;
    sliceLongMap: ReturnType<typeof vtkMapper.newInstance>;
    streams: ReturnType<typeof vtkActor.newInstance>;
    streamsMap: ReturnType<typeof vtkMapper.newInstance>;
    ctfRbc: ReturnType<typeof vtkColorTransferFunction.newInstance>;
    ctfPlt: ReturnType<typeof vtkColorTransferFunction.newInstance>;
    ctfFluid: ReturnType<typeof vtkColorTransferFunction.newInstance>;
  } | null>(null);

  const staticRef = useRef<{ vesselFull: any; vesselCut: any; thrombus: any }>({
    vesselFull: null,
    vesselCut: null,
    thrombus: null,
  });

  const parsedFramesRef = useRef<
    Array<{
      rbcs: any;
      plts: any;
      sliceLong: any;
      streams: any;
    }>
  >([]);

  const [rangeRbc, setRangeRbc] = useState<[number, number]>([0, 40]);
  const [rangeFluid, setRangeFluid] = useState<[number, number]>([0, 30]);
  const camInitDoneRef = useRef<string>('');

  // Initialize single WebGL render window once
  useEffect(() => {
    const el = hostRef.current;
    if (!el) return;
    const grw = vtkGenericRenderWindow.newInstance({ background: [0.02, 0.032, 0.068] });
    grw.setContainer(el);
    grw.resize();
    grwRef.current = grw;

    const ren = grw.getRenderer();
    const ctfRbc = vtkColorTransferFunction.newInstance();
    const ctfPlt = vtkColorTransferFunction.newInstance();
    const ctfFluid = vtkColorTransferFunction.newInstance();
    applyCtf(ctfPlt, PLT_SHEAR_STOPS, 0, 4500);

    const makeLayer = (opacity = 1.0, scalarMode: 'point' | 'none' = 'point', ctf = ctfFluid) => {
      const mapper = vtkMapper.newInstance();
      if (scalarMode === 'point') {
        mapper.setScalarMode(ScalarMode.USE_POINT_FIELD_DATA);
        mapper.setColorMode(ColorMode.MAP_SCALARS);
        mapper.setLookupTable(ctf);
        mapper.setUseLookupTableScalarRange(true);
      } else {
        mapper.setScalarVisibility(false);
      }
      const actor = vtkActor.newInstance();
      actor.setMapper(mapper);
      actor.getProperty().setOpacity(opacity);
      ren.addActor(actor);
      return [actor, mapper] as const;
    };

    const [rbcs, rbcsMap] = makeLayer(1.0, 'point', ctfRbc);
    rbcs.getProperty().setAmbient(0.28);
    rbcs.getProperty().setDiffuse(0.78);
    rbcs.getProperty().setSpecular(0.42);
    rbcs.getProperty().setSpecularPower(34);

    const [plts, pltsMap] = makeLayer(1.0, 'point', ctfPlt);
    plts.getProperty().setAmbient(0.35);
    plts.getProperty().setDiffuse(0.75);
    plts.getProperty().setSpecular(0.5);
    plts.getProperty().setSpecularPower(36);

    const [vessel, vesselMap] = makeLayer(0.26, 'none');
    vessel.getProperty().setColor(0.84, 0.42, 0.50);
    vessel.getProperty().setAmbient(0.22);
    vessel.getProperty().setSpecular(0.25);

    const [thrombus, thrombusMap] = makeLayer(0.88, 'none');
    thrombus.getProperty().setColor(0.95, 0.55, 0.14);
    thrombus.getProperty().setAmbient(0.30);
    thrombus.getProperty().setDiffuse(0.75);
    thrombus.getProperty().setSpecular(0.35);

    const [sliceLong, sliceLongMap] = makeLayer(0.58, 'point', ctfFluid);

    const [streams, streamsMap] = makeLayer(0.85, 'point', ctfFluid);
    streams.getProperty().setLineWidth(1.8);

    actorsRef.current = {
      rbcs,
      rbcsMap,
      plts,
      pltsMap,
      vessel,
      vesselMap,
      thrombus,
      thrombusMap,
      sliceLong,
      sliceLongMap,
      streams,
      streamsMap,
      ctfRbc,
      ctfPlt,
      ctfFluid,
    };

    const ro = new ResizeObserver(() => grw.resize());
    ro.observe(el);

    return () => {
      ro.disconnect();
      grw.delete();
      grwRef.current = null;
      actorsRef.current = null;
    };
  }, []);

  // Pre-parse all 16 VTP frames when a new case finishes loading
  useEffect(() => {
    if (!frames || frames.length === 0) {
      parsedFramesRef.current = [];
      staticRef.current = { vesselFull: null, vesselCut: null, thrombus: null };
      return;
    }
    const vFull = parseVtp(frames[0].vtps.vessel);
    staticRef.current = {
      vesselFull: vFull,
      vesselCut: clipVesselFrontHalf(vFull),
      thrombus: parseVtp(frames[0].vtps.thrombus),
    };
    parsedFramesRef.current = frames.map((fr) => ({
      rbcs: parseVtp(fr.vtps.rbcs),
      plts: parseVtp(fr.vtps.platelets),
      sliceLong: parseVtp(fr.vtps.slice_long),
      streams: parseVtp(fr.vtps.streamlines),
    }));
  }, [frames]);

  // Compute global min/max across all frames for shared consistent colorbars
  useEffect(() => {
    const parsed = parsedFramesRef.current;
    if (parsed.length === 0) return;

    let rLo = Infinity, rHi = -Infinity;
    let fLo = Infinity, fHi = -Infinity;

    for (const pf of parsed) {
      const ra = pf.rbcs.getPointData().getArrayByName(rbcField);
      if (ra) {
        const [a, b] = ra.getRange();
        rLo = Math.min(rLo, a);
        rHi = Math.max(rHi, b);
      }
      const fa = pf.sliceLong.getPointData().getArrayByName(fluidField);
      if (fa) {
        const [a, b] = fa.getRange();
        fLo = Math.min(fLo, a);
        fHi = Math.max(fHi, b);
      }
    }
    if (!Number.isFinite(rLo) || rHi <= rLo) {
      rLo = 0;
      rHi = 10;
    }
    if (rbcField === 'Deform_idx') {
      rLo = 0.25;
      rHi = Math.max(0.75, rHi);
    }
    if (!Number.isFinite(fLo) || fHi <= fLo) {
      fLo = 0;
      fHi = 10;
    }

    setRangeRbc([rLo, rHi]);
    setRangeFluid([fLo, fHi]);

    const acts = actorsRef.current;
    if (acts) {
      applyCtf(acts.ctfRbc, RBC_BLOOD_STOPS, rLo, rHi);
      const stops =
        palette === 'shear_vwf'
          ? PLT_SHEAR_STOPS
          : palette === 'coolwarm'
            ? COOLWARM_STOPS
            : palette === 'viridis'
              ? VIRIDIS_STOPS
              : PLASMA_BLOOD_STOPS;
      applyCtf(acts.ctfFluid, stops, fLo, fHi);
      applyCtf(acts.ctfPlt, PLT_SHEAR_STOPS, 0, Math.max(3500, fHi));
    }
  }, [frames, rbcField, fluidField, palette]);

  // Bind current frame meshes & flags without resetting camera
  useEffect(() => {
    const grw = grwRef.current;
    const acts = actorsRef.current;
    const parsed = parsedFramesRef.current;
    const stat = staticRef.current;
    if (!grw || !acts || parsed.length === 0) return;

    const pf = parsed[Math.min(Math.max(activeFrame, 0), parsed.length - 1)];

    acts.rbcsMap.setInputData(pf.rbcs);
    acts.rbcsMap.setColorByArrayName(rbcField);
    acts.rbcsMap.setScalarRange(rangeRbc[0], rangeRbc[1]);
    acts.rbcs.setVisibility(showRbcs && (pf.rbcs?.getNumberOfPolys?.() ?? 0) > 0);
    acts.rbcs.getProperty().setEdgeVisibility(showEdges);

    acts.pltsMap.setInputData(pf.plts);
    acts.pltsMap.setColorByArrayName('Shear_s');
    acts.plts.setVisibility(showPlts && (pf.plts?.getNumberOfPolys?.() ?? 0) > 0);

    if (stat.vesselFull) {
      acts.vesselMap.setInputData(cutaway ? stat.vesselCut : stat.vesselFull);
      acts.vessel.setVisibility(showVessel);
      acts.vessel.getProperty().setOpacity(wallOpacity);
    }

    if (stat.thrombus) {
      acts.thrombusMap.setInputData(stat.thrombus);
      acts.thrombus.setVisibility(showThrombus && (stat.thrombus?.getNumberOfPolys?.() ?? 0) > 0);
    }

    acts.sliceLongMap.setInputData(pf.sliceLong);
    acts.sliceLongMap.setColorByArrayName(fluidField);
    acts.sliceLongMap.setScalarRange(rangeFluid[0], rangeFluid[1]);
    acts.sliceLong.setVisibility(showLong && (pf.sliceLong?.getNumberOfPolys?.() ?? 0) > 0);

    acts.streamsMap.setInputData(pf.streams);
    acts.streamsMap.setColorByArrayName(fluidField === 'Shear_s' ? 'Shear_s' : 'U_mms');
    acts.streamsMap.setScalarRange(rangeFluid[0], rangeFluid[1]);
    acts.streams.setVisibility(showStreams && (pf.streams?.getNumberOfLines?.() ?? 0) > 0);

    const caseId = result?.case_key || '';
    if (caseId && camInitDoneRef.current !== caseId) {
      camInitDoneRef.current = caseId;
      const ren = grw.getRenderer();
      ren.resetCamera();
      const cam = ren.getActiveCamera();
      const fp = cam.getFocalPoint();
      const d = cam.getDistance();
      cam.setPosition(fp[0] + 0.16 * d, fp[1] + 0.24 * d, fp[2] + 0.94 * d);
      cam.setViewUp(0, 1, 0);
      ren.resetCameraClippingRange();
    }

    grw.getRenderWindow().render();
  }, [
    activeFrame,
    frames,
    result?.case_key,
    rbcField,
    fluidField,
    rangeRbc,
    rangeFluid,
    palette,
    showRbcs,
    showPlts,
    showVessel,
    wallOpacity,
    cutaway,
    showThrombus,
    showLong,
    showStreams,
    showEdges,
  ]);

  const setCameraPreset = (preset: 'iso' | 'side' | 'axial' | 'closeup') => {
    const grw = grwRef.current;
    if (!grw) return;
    const ren = grw.getRenderer();
    ren.resetCamera();
    const cam = ren.getActiveCamera();
    const fp = cam.getFocalPoint();
    const d = cam.getDistance();
    if (preset === 'side') {
      cam.setPosition(fp[0], fp[1], fp[2] + d);
      cam.setViewUp(0, 1, 0);
    } else if (preset === 'axial') {
      // Looking axially straight down the vessel -> shows Cell-Free Layer & Platelet Margination ring!
      cam.setPosition(fp[0] + 1.15 * d, fp[1] + 0.04 * d, fp[2] + 0.04 * d);
      cam.setViewUp(0, 1, 0);
    } else if (preset === 'closeup') {
      cam.setPosition(fp[0] + 0.08 * d, fp[1] + 0.12 * d, fp[2] + 0.56 * d);
      cam.setViewUp(0, 1, 0);
    } else {
      cam.setPosition(fp[0] + 0.16 * d, fp[1] + 0.24 * d, fp[2] + 0.94 * d);
      cam.setViewUp(0, 1, 0);
    }
    ren.resetCameraClippingRange();
    grw.getRenderWindow().render();
  };

  const st = frames[activeFrame]?.stats;
  const totalFrames = Math.max(frames.length, 1);

  return (
    <div className="viewer-card">
      <div className="vtk-wrap">
        <div ref={hostRef} className="vtk-canvas-host" />

        <div className="viewer-hud-top">
          <div className="hud-badge">
            <strong>{st ? `t = ${st.t_ms} ms` : 'HemoCell 2.6 LBM-IBM'}</strong>
            {st && (
              <>
                {' · '}U_max <strong>{st.u_max_mms} mm/s</strong>
                {' · '}γ̇_max <strong>{st.shear_max_s} s⁻¹</strong>
                {' · '}CFL <strong>{st.cfl_um} µm</strong>
                {' · '}η_rel <strong>{st.eta_rel}×</strong>
              </>
            )}
          </div>
          <div className="cam-btns">
            <button type="button" onClick={onToggleCutaway}>
              <Scissors size={11} style={{ marginRight: 4, verticalAlign: -1 }} />
              {cutaway ? (lang === 'zh' ? '前壁半剖' : 'Cutaway') : lang === 'zh' ? '完整管壁' : 'Full Tube'}
            </button>
            <button type="button" onClick={() => setCameraPreset('iso')}>
              <Compass size={11} style={{ marginRight: 4, verticalAlign: -1 }} />
              3D Iso
            </button>
            <button type="button" onClick={() => setCameraPreset('side')}>
              {lang === 'zh' ? '侧向纵剖' : 'Side View'}
            </button>
            <button type="button" onClick={() => setCameraPreset('axial')}>
              <Layers size={11} style={{ marginRight: 4, verticalAlign: -1 }} />
              {lang === 'zh' ? '轴向无细胞层' : 'Axial CFL'}
            </button>
            <button type="button" onClick={() => setCameraPreset('closeup')}>
              {lang === 'zh' ? '血栓特写' : 'Thrombus Zoom'}
            </button>
          </div>
        </div>

        <div className="colorbar-hud">
          <div style={{ fontWeight: 600 }}>
            {rbcField === 'Force_pN'
              ? 'RBC Membrane Force [pN]'
              : rbcField === 'Velocity_mms'
                ? 'RBC Speed [mm/s]'
                : 'RBC Deformation Index'}
          </div>
          <div className="cbar-grad" style={{ background: RBC_CBAR_CSS }} />
          <div className="cbar-ticks">
            <span>{rangeRbc[0].toFixed(1)}</span>
            <span>{((rangeRbc[0] + rangeRbc[1]) * 0.5).toFixed(1)}</span>
            <span>{rangeRbc[1].toFixed(1)}</span>
          </div>

          <div style={{ marginTop: 6, fontWeight: 600 }}>
            {fluidField === 'U_mms'
              ? 'Plasma Velocity [mm/s]'
              : fluidField === 'Shear_s'
                ? 'Shear Rate γ̇ [s⁻¹]'
                : 'Vorticity [s⁻¹]'}
          </div>
          <div className="cbar-grad" style={{ background: PALETTE_CSS[palette] }} />
          <div className="cbar-ticks">
            <span>{rangeFluid[0].toFixed(0)}</span>
            <span>{((rangeFluid[0] + rangeFluid[1]) * 0.5).toFixed(0)}</span>
            <span>{rangeFluid[1].toFixed(0)}</span>
          </div>
        </div>

        {(framesLoading || solving) && (
          <div className="viewer-loading">
            <div style={{ fontSize: 14, fontWeight: 600 }}>
              {solving ? t.runningBtn : t.loadingScene}
            </div>
            <div style={{ fontSize: 12, color: 'var(--muted)' }}>{t.loadingSub}</div>
          </div>
        )}
      </div>

      {/* Transient Microscale Playback Scrubber */}
      <div className="timeline-bar">
        <button type="button" className="play-btn" onClick={onTogglePlay} disabled={frames.length === 0}>
          {playing ? <Pause size={14} /> : <Play size={14} />}
          {playing ? t.phasePause : t.phasePlay}
        </button>

        <button
          type="button"
          className="icon-btn"
          onClick={() => onChangeFrame((activeFrame - 1 + totalFrames) % totalFrames)}
          disabled={frames.length === 0}
        >
          <SkipBack size={14} />
        </button>
        <button
          type="button"
          className="icon-btn"
          onClick={() => onChangeFrame((activeFrame + 1) % totalFrames)}
          disabled={frames.length === 0}
        >
          <SkipForward size={14} />
        </button>

        <div className="phase-track">
          <div className="phase-meta">
            <span>
              {t.phaseLabel}: <strong>{st ? `${st.t_ms} ms` : '0.0 ms'}</strong>
              {st && st.shear_max_s >= 3000 && (
                <span style={{ color: '#f472b6', fontWeight: 600, marginLeft: 8 }}>
                  ⚠ vWF High-Shear ({st.shear_max_s} s⁻¹)
                </span>
              )}
            </span>
            <span>
              Frame {activeFrame + 1} / {frames.length || 16}
            </span>
          </div>
          <input
            type="range"
            min={0}
            max={Math.max(frames.length - 1, 0)}
            value={activeFrame}
            onChange={(e) => onChangeFrame(Number(e.target.value))}
          />
        </div>

        <div className="speed-pills">
          {[0.5, 1, 2].map((s) => (
            <button key={s} type="button" className={speed === s ? 'active' : ''} onClick={() => onChangeSpeed(s)}>
              {s}×
            </button>
          ))}
        </div>
      </div>
    </div>
  );
};
