import React from 'react';
import { TRANSLATIONS, type Lang } from '../i18n';
import type { HemoSimMetrics } from '../types';

interface Props {
  lang: Lang;
  metrics: HemoSimMetrics;
  activeFrame: number;
  totalFrames: number;
  onSelectFrame: (idx: number) => void;
}

function buildPolyline(
  xs: number[],
  ys: number[],
  xMin: number,
  xMax: number,
  yMin: number,
  yMax: number,
  w: number,
  h: number,
  padL: number,
  padR: number,
  padT: number,
  padB: number
) {
  const pw = w - padL - padR;
  const ph = h - padT - padB;
  const dx = Math.max(xMax - xMin, 1e-6);
  const dy = Math.max(yMax - yMin, 1e-6);
  return xs
    .map((x, i) => {
      const px = padL + ((x - xMin) / dx) * pw;
      const py = padT + (1 - (ys[i] - yMin) / dy) * ph;
      return `${px.toFixed(1)},${py.toFixed(1)}`;
    })
    .join(' ');
}

export const HemoCellCharts: React.FC<Props> = ({
  lang,
  metrics,
  activeFrame,
  totalFrames,
  onSelectFrame,
}) => {
  const t = TRANSLATIONS[lang];
  const ts = metrics.timeseries;
  const rp = metrics.radial_profile;
  const n = ts.t_ms.length;
  if (n < 2) return null;

  const tMax = Math.max(ts.t_ms[n - 1], 0.01);
  const curFrac = activeFrame / Math.max(totalFrames - 1, 1);

  const handleSvgClick = (e: React.MouseEvent<SVGSVGElement>, padL: number, padR: number, w: number) => {
    const rect = e.currentTarget.getBoundingClientRect();
    const relX = ((e.clientX - rect.left) / rect.width) * w;
    const frac = Math.min(1, Math.max(0, (relX - padL) / (w - padL - padR)));
    onSelectFrame(Math.round(frac * Math.max(totalFrames - 1, 1)));
  };

  // --- Panel 1: Radial Margination Histogram (RBC Axial Core vs PLT Wall Margination) ---
  const W1 = 360, H1 = 195, pL1 = 34, pR1 = 16, pT1 = 14, pB1 = 26;
  const radMax = Math.max(30, ...rp.rbc_density, ...rp.plt_density) * 1.12;
  const barGroupW = (W1 - pL1 - pR1) / Math.max(rp.r_centers.length, 1);

  // --- Panel 2: Transient Hemorheology (Mean Velocity & Relative Apparent Viscosity) ---
  const W2 = 380, H2 = 195, pL2 = 36, pR2 = 34, pT2 = 14, pB2 = 24;
  const uMax = Math.max(5, ...ts.u_mean_mms) * 1.15;
  const etaMax = Math.max(2.0, ...ts.eta_rel) * 1.12;
  const ptsVel = buildPolyline(ts.t_ms, ts.u_mean_mms, 0, tMax, 0, uMax, W2, H2, pL2, pR2, pT2, pB2);
  const ptsEta = buildPolyline(ts.t_ms, ts.eta_rel, 0, tMax, 0.8, etaMax, W2, H2, pL2, pR2, pT2, pB2);
  const curX2 = pL2 + curFrac * (W2 - pL2 - pR2);

  // --- Panel 3: Thrombosis Shear Rate Risk vs vWF Unfolding Threshold (3000 s^-1) ---
  const W3 = 380, H3 = 195, pL3 = 42, pR3 = 34, pT3 = 14, pB3 = 24;
  const shMax = Math.max(4000, ...ts.shear_max_s) * 1.1;
  const defMax = Math.max(0.8, ...ts.deform_idx) * 1.1;
  const ptsSh = buildPolyline(ts.t_ms, ts.shear_max_s, 0, tMax, 0, shMax, W3, H3, pL3, pR3, pT3, pB3);
  const ptsDef = buildPolyline(ts.t_ms, ts.deform_idx, 0, tMax, 0, defMax, W3, H3, pL3, pR3, pT3, pB3);
  const yVwf = pT3 + (1 - 3000 / shMax) * (H3 - pT3 - pB3);
  const curX3 = pL3 + curFrac * (W3 - pL3 - pR3);

  return (
    <div className="charts-card">
      <div style={{ fontSize: 12, fontWeight: 600, color: '#f8fafc' }}>{t.chartsTitle}</div>

      <div className="charts-grid-3">
        {/* Panel 1: Radial Margination Profile */}
        <div className="chart-panel">
          <div className="chart-panel-title">
            <span>{t.radTitle}</span>
            <span className="legend-inline">
              <span style={{ color: '#ef4444' }}>■ RBC</span>
              <span style={{ color: '#facc15' }}>■ PLT</span>
            </span>
          </div>
          <svg viewBox={`0 0 ${W1} ${H1}`} style={{ width: '100%', height: 'auto', display: 'block' }}>
            {[0, 0.33, 0.66, 1].map((g) => {
              const y = pT1 + g * (H1 - pT1 - pB1);
              return <line key={g} x1={pL1} y1={y} x2={W1 - pR1} y2={y} stroke="rgba(148,163,184,0.12)" />;
            })}
            {/* Highlight outer 25% wall margination / CFL zone */}
            <rect
              x={pL1 + 0.72 * (W1 - pL1 - pR1)}
              y={pT1}
              width={0.28 * (W1 - pL1 - pR1)}
              height={H1 - pT1 - pB1}
              fill="rgba(250, 204, 21, 0.08)"
            />
            {rp.r_centers.map((rc, i) => {
              const gx = pL1 + i * barGroupW;
              const hRbc = (rp.rbc_density[i] / radMax) * (H1 - pT1 - pB1);
              const hPlt = (rp.plt_density[i] / radMax) * (H1 - pT1 - pB1);
              const bw = Math.max(4, barGroupW * 0.36);
              return (
                <g key={rc}>
                  <rect x={gx + 2} y={H1 - pB1 - hRbc} width={bw} height={hRbc} rx="2" fill="#ef4444" opacity="0.88" />
                  <rect x={gx + bw + 4} y={H1 - pB1 - hPlt} width={bw} height={hPlt} rx="2" fill="#facc15" opacity="0.92" />
                  <text x={gx + barGroupW * 0.45} y={H1 - 8} fill="#94a3b8" fontSize="8" textAnchor="middle">
                    {rc.toFixed(1)}
                  </text>
                </g>
              );
            })}
            <text x={4} y={pT1 + 8} fill="#94a3b8" fontSize="8">{Math.round(radMax)}%</text>
            <text x={pL1 + 0.86 * (W1 - pL1 - pR1)} y={pT1 + 10} fill="#facc15" fontSize="8" textAnchor="middle">
              CFL / Wall
            </text>
          </svg>
        </div>

        {/* Panel 2: Hemorheology */}
        <div className="chart-panel">
          <div className="chart-panel-title">
            <span>{t.rheoTitle}</span>
            <span className="legend-inline">
              <span style={{ color: '#38bdf8' }}>━ U_mean</span>
              <span style={{ color: '#fb923c' }}>━ η_rel</span>
            </span>
          </div>
          <svg
            viewBox={`0 0 ${W2} ${H2}`}
            style={{ width: '100%', height: 'auto', cursor: 'pointer', display: 'block' }}
            onClick={(e) => handleSvgClick(e, pL2, pR2, W2)}
          >
            {[0, 0.25, 0.5, 0.75, 1].map((g) => {
              const y = pT2 + g * (H2 - pT2 - pB2);
              return <line key={g} x1={pL2} y1={y} x2={W2 - pR2} y2={y} stroke="rgba(148,163,184,0.12)" />;
            })}
            <polyline fill="none" stroke="#38bdf8" strokeWidth="2.1" points={ptsVel} />
            <polyline fill="none" stroke="#fb923c" strokeWidth="2.0" strokeDasharray="4 2" points={ptsEta} />
            <line x1={curX2} y1={pT2} x2={curX2} y2={H2 - pB2} stroke="#f8fafc" strokeWidth="1.2" strokeDasharray="3 3" />
            <text x={4} y={pT2 + 9} fill="#38bdf8" fontSize="9">{uMax.toFixed(1)}</text>
            <text x={4} y={H2 - pB2} fill="#94a3b8" fontSize="8">mm/s</text>
            <text x={W2 - pR2 + 3} y={pT2 + 9} fill="#fb923c" fontSize="9">{etaMax.toFixed(1)}×</text>
            <text x={W2 - pR2 + 3} y={H2 - pB2} fill="#fb923c" fontSize="9">0.8×</text>
            <text x={pL2} y={H2 - 6} fill="#94a3b8" fontSize="9">0 ms</text>
            <text x={W2 - pR2 - 30} y={H2 - 6} fill="#94a3b8" fontSize="9">{tMax.toFixed(2)} ms</text>
          </svg>
        </div>

        {/* Panel 3: Thrombosis High-Shear Risk */}
        <div className="chart-panel">
          <div className="chart-panel-title">
            <span>{t.thromTitle}</span>
            <span className="legend-inline">
              <span style={{ color: '#ec4899' }}>━ γ̇_max</span>
              <span style={{ color: '#34d399' }}>━ Deform</span>
            </span>
          </div>
          <svg
            viewBox={`0 0 ${W3} ${H3}`}
            style={{ width: '100%', height: 'auto', cursor: 'pointer', display: 'block' }}
            onClick={(e) => handleSvgClick(e, pL3, pR3, W3)}
          >
            {[0, 0.25, 0.5, 0.75, 1].map((g) => {
              const y = pT3 + g * (H3 - pT3 - pB3);
              return <line key={g} x1={pL3} y1={y} x2={W3 - pR3} y2={y} stroke="rgba(148,163,184,0.12)" />;
            })}
            <line x1={pL3} y1={yVwf} x2={W3 - pR3} y2={yVwf} stroke="#facc15" strokeWidth="1.2" strokeDasharray="5 3" />
            <text x={pL3 + 4} y={yVwf - 3} fill="#facc15" fontSize="8">vWF 3000 s⁻¹</text>
            <polyline fill="none" stroke="#ec4899" strokeWidth="2.2" points={ptsSh} />
            <polyline fill="none" stroke="#34d399" strokeWidth="1.8" points={ptsDef} />
            <line x1={curX3} y1={pT3} x2={curX3} y2={H3 - pB3} stroke="#f8fafc" strokeWidth="1.2" strokeDasharray="3 3" />
            <text x={4} y={pT3 + 9} fill="#ec4899" fontSize="9">{Math.round(shMax)}</text>
            <text x={4} y={H3 - pB3} fill="#94a3b8" fontSize="8">0 s⁻¹</text>
            <text x={W3 - pR3 + 3} y={pT3 + 9} fill="#34d399" fontSize="9">{defMax.toFixed(2)}</text>
            <text x={pL3} y={H3 - 6} fill="#94a3b8" fontSize="9">0 ms</text>
            <text x={W3 - pR3 - 30} y={H3 - 6} fill="#94a3b8" fontSize="9">{tMax.toFixed(2)} ms</text>
          </svg>
        </div>
      </div>
    </div>
  );
};
