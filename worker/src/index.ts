export interface Env {
  HEMOCELL_KV: KVNamespace;
  RATE_LIMIT_KV: KVNamespace;
  COMPUTE_BASE_URL?: string;
  COMPUTE_AUTH_TOKEN?: string;
  ALLOWED_ORIGIN: string;
  MAX_RUNS_PER_IP_PER_HOUR: string;
  ASSETS?: Fetcher;
}

interface HemoSimParams {
  scenario:
    | 'micro_aneurysm_stasis'
    | 'stent_strut_thrombus'
    | 'concentric_venturi_hemolysis'
    | 'malaria_microembolism'
    | 'tandem_micro_thrombi'
    | 'polycythemia_sludge'
    | 'vasospasm_focal'
    | 'curved_arteriole_dean'
    | 'fusiform_micro_aneurysm'
    | 'venular_micro_valve'
    | 'double_venular_valve'
    | 'eccentric_plaque_ulcer'
    | 'backward_step_recirc'
    | 'spiral_micro_coil'
    | 'bifurcating_capillary_pinch'
    | 'beaded_fmd_microvessel'
    | 'dual_pillar_microfilter'
    | 'bilobed_micro_aneurysm'
    | 'capillary_parachute'
    | 'arteriole_margination'
    | 'stenosis_thrombus'
    | 'sickle_stiff_rbc';
  vessel_diameter_um: number;
  hematocrit_pct: number;
  pressure_grad_kpa_mm: number;
  rbc_stiffness_scale: number;
  stenosis_pct: number;
}

const VALID_FILES = new Set([
  'metrics.json',
  'bundle_0.json',
  'bundle_1.json',
  'bundle_2.json',
  'bundle_3.json',
]);

function corsHeaders(env: Env): Record<string, string> {
  return {
    'Access-Control-Allow-Origin': env.ALLOWED_ORIGIN || '*',
    'Access-Control-Allow-Methods': 'GET, POST, OPTIONS',
    'Access-Control-Allow-Headers': 'Content-Type, Authorization',
  };
}

function jsonResp(data: unknown, status: number, env: Env): Response {
  return new Response(JSON.stringify(data), {
    status,
    headers: { 'Content-Type': 'application/json; charset=utf-8', ...corsHeaders(env) },
  });
}

function normalize(raw: Partial<HemoSimParams>): HemoSimParams {
  const sRaw = String(raw.scenario ?? 'stenosis_thrombus').toLowerCase().trim();
  const scenario: HemoSimParams['scenario'] =
    sRaw === 'micro_aneurysm_stasis'
      ? 'micro_aneurysm_stasis'
      : sRaw === 'stent_strut_thrombus'
        ? 'stent_strut_thrombus'
        : sRaw === 'concentric_venturi_hemolysis'
          ? 'concentric_venturi_hemolysis'
          : sRaw === 'malaria_microembolism'
            ? 'malaria_microembolism'
            : sRaw === 'tandem_micro_thrombi'
              ? 'tandem_micro_thrombi'
              : sRaw === 'polycythemia_sludge'
                ? 'polycythemia_sludge'
                : sRaw === 'vasospasm_focal'
                  ? 'vasospasm_focal'
                  : sRaw === 'curved_arteriole_dean'
                    ? 'curved_arteriole_dean'
                    : sRaw === 'fusiform_micro_aneurysm'
                      ? 'fusiform_micro_aneurysm'
                      : sRaw === 'venular_micro_valve'
                        ? 'venular_micro_valve'
                        : sRaw === 'double_venular_valve'
                          ? 'double_venular_valve'
                          : sRaw === 'eccentric_plaque_ulcer'
                            ? 'eccentric_plaque_ulcer'
                            : sRaw === 'backward_step_recirc'
                              ? 'backward_step_recirc'
                              : sRaw === 'spiral_micro_coil'
                                ? 'spiral_micro_coil'
                                : sRaw === 'bifurcating_capillary_pinch'
                                  ? 'bifurcating_capillary_pinch'
                                  : sRaw === 'beaded_fmd_microvessel'
                                    ? 'beaded_fmd_microvessel'
                                    : sRaw === 'dual_pillar_microfilter'
                                      ? 'dual_pillar_microfilter'
                                      : sRaw === 'bilobed_micro_aneurysm'
                                        ? 'bilobed_micro_aneurysm'
                                        : sRaw === 'capillary_parachute'
              ? 'capillary_parachute'
              : sRaw === 'arteriole_margination'
                ? 'arteriole_margination'
                : sRaw === 'sickle_stiff_rbc'
                  ? 'sickle_stiff_rbc'
                  : 'stenosis_thrombus';
  const vessel_diameter_um = Number(Math.min(Math.max(Number(raw.vessel_diameter_um ?? 22.0), 10.0), 26.0).toFixed(1));
  const hematocrit_pct = Number(Math.min(Math.max(Number(raw.hematocrit_pct ?? 22), 8), 32).toFixed(0));
  const pressure_grad_kpa_mm = Number(Math.min(Math.max(Number(raw.pressure_grad_kpa_mm ?? 2.4), 0.6), 6.0).toFixed(2));
  const rbc_stiffness_scale = Number(Math.min(Math.max(Number(raw.rbc_stiffness_scale ?? 1.0), 0.5), 6.0).toFixed(2));
  const stenosis_pct = Number(Math.min(Math.max(Number(raw.stenosis_pct ?? 42), 0), 55).toFixed(0));
  return {
    scenario,
    vessel_diameter_um,
    hematocrit_pct,
    pressure_grad_kpa_mm,
    rbc_stiffness_scale,
    stenosis_pct,
  };
}

async function caseKeyOf(p: HemoSimParams): Promise<string> {
  const canonical =
    `hemocell1|s=${p.scenario}|d=${p.vessel_diameter_um.toFixed(1)}|h=${p.hematocrit_pct.toFixed(0)}|` +
    `dp=${p.pressure_grad_kpa_mm.toFixed(2)}|st=${p.rbc_stiffness_scale.toFixed(2)}|th=${p.stenosis_pct.toFixed(0)}`;
  const digest = await crypto.subtle.digest('SHA-256', new TextEncoder().encode(canonical));
  return Array.from(new Uint8Array(digest))
    .map((b) => b.toString(16).padStart(2, '0'))
    .join('')
    .slice(0, 16);
}

function buildUrls(caseKey: string) {
  return {
    metrics: `/api/results/${caseKey}/metrics.json`,
    bundles: [
      `/api/results/${caseKey}/bundle_0.json`,
      `/api/results/${caseKey}/bundle_1.json`,
      `/api/results/${caseKey}/bundle_2.json`,
      `/api/results/${caseKey}/bundle_3.json`,
    ],
  };
}

export default {
  async fetch(request: Request, env: Env): Promise<Response> {
    if (request.method === 'OPTIONS') {
      return new Response(null, { status: 204, headers: corsHeaders(env) });
    }

    const url = new URL(request.url);
    const path = url.pathname;

    if (!path.startsWith('/api/')) {
      if (env.ASSETS) return env.ASSETS.fetch(request);
      return new Response('Not Found', { status: 404 });
    }

    if (path === '/api/health') {
      return jsonResp(
        {
          status: 'ok',
          service: 'hemocell-rbc-thrombus-cloud',
          solver: 'HemoCell 2.6 + Palabos D3Q19 Fine-Mesh (0.50 µm LBM + 1,280-tri Zavodszky RBC + Oblate PLT)',
          compute_configured: Boolean(env.COMPUTE_BASE_URL),
        },
        200,
        env
      );
    }

    if (path === '/api/cases' && request.method === 'GET') {
      const raw = await env.HEMOCELL_KV.get('index:cases');
      const kvList: Array<{ case_key: string }> = raw ? JSON.parse(raw) : [];
      let staticList: Array<{ case_key: string }> = [];
      if (env.ASSETS) {
        try {
          const sr = await env.ASSETS.fetch(new Request(new URL('/precomputed/index.json', request.url)));
          if (sr.ok) staticList = (await sr.json()) as Array<{ case_key: string }>;
        } catch {}
      }
      const seen = new Set(staticList.map((x) => x.case_key));
      return jsonResp({ cases: [...staticList, ...kvList.filter((x) => !seen.has(x.case_key))] }, 200, env);
    }

    const resMatch = path.match(/^\/api\/results\/([a-f0-9]{16})\/([a-z0-9_.-]+)$/);
    if (resMatch && (request.method === 'GET' || request.method === 'HEAD')) {
      const [, caseKey, fname] = resMatch;
      if (!VALID_FILES.has(fname)) return jsonResp({ error: 'Invalid file' }, 400, env);
      let val = await env.HEMOCELL_KV.get(`case:${caseKey}:${fname}`);
      if (!val && env.ASSETS) {
        try {
          const ar = await env.ASSETS.fetch(new Request(new URL(`/precomputed/${caseKey}/${fname}`, request.url)));
          if (ar.ok) val = await ar.text();
        } catch {}
      }
      if (!val) return jsonResp({ error: 'Not found in KV or Edge Assets' }, 404, env);
      return new Response(request.method === 'HEAD' ? null : val, {
        status: 200,
        headers: {
          'Content-Type': 'application/json; charset=utf-8',
          'Cache-Control': 'public, max-age=31536000, immutable',
          ...corsHeaders(env),
        },
      });
    }

    if (path === '/api/simulate' && request.method === 'POST') {
      let body: Partial<HemoSimParams> & { force?: boolean } = {};
      try {
        body = (await request.json()) as Partial<HemoSimParams> & { force?: boolean };
      } catch {
        return jsonResp({ error: 'Invalid JSON body' }, 400, env);
      }

      const params = normalize(body);
      const caseKey = await caseKeyOf(params);

      if (!body.force) {
        let cachedRaw = await env.HEMOCELL_KV.get(`case:${caseKey}:metrics.json`);
        if (!cachedRaw && env.ASSETS) {
          try {
            const ar = await env.ASSETS.fetch(new Request(new URL(`/precomputed/${caseKey}/metrics.json`, request.url)));
            if (ar.ok) cachedRaw = await ar.text();
          } catch {}
        }
        if (cachedRaw) {
          return jsonResp(
            {
              status: 'ok',
              cached: true,
              backend: 'cloudflare-kv-cache',
              case_key: caseKey,
              metrics: JSON.parse(cachedRaw),
              urls: buildUrls(caseKey),
            },
            200,
            env
          );
        }
      }

      if (!env.COMPUTE_BASE_URL) return jsonResp({ error: 'COMPUTE_BASE_URL missing' }, 503, env);

      const ip = request.headers.get('CF-Connecting-IP') || 'anon';
      const hourBucket = Math.floor(Date.now() / 3600000);
      const rlKey = `rl:hemocell:${ip}:${hourBucket}`;
      const limit = Math.max(1, parseInt(env.MAX_RUNS_PER_IP_PER_HOUR || '30', 10));
      const used = parseInt((await env.RATE_LIMIT_KV.get(rlKey)) || '0', 10);
      if (used >= limit) return jsonResp({ error: `Hourly cloud quota reached (${limit}/hr).` }, 429, env);

      const base = env.COMPUTE_BASE_URL.replace(/\/$/, '');
      const headers: Record<string, string> = { 'Content-Type': 'application/json' };
      if (env.COMPUTE_AUTH_TOKEN) headers['Authorization'] = `Bearer ${env.COMPUTE_AUTH_TOKEN}`;

      const modalRes = await fetch(`${base}/simulate`, {
        method: 'POST',
        headers,
        body: JSON.stringify(params),
      });
      if (!modalRes.ok) {
        const errText = await modalRes.text();
        return jsonResp({ error: `HemoCell Cloud LBM-IBM failed (${modalRes.status}): ${errText.slice(0, 600)}` }, 502, env);
      }

      const payload = (await modalRes.json()) as {
        metrics: { case_key?: string } & Record<string, unknown>;
        bundles: Record<string, unknown>;
      };

      try {
        const writes: Promise<void>[] = [
          env.HEMOCELL_KV.put(`case:${caseKey}:metrics.json`, JSON.stringify(payload.metrics)),
        ];
        for (const [bname, bdata] of Object.entries(payload.bundles || {})) {
          if (VALID_FILES.has(bname) && bdata) {
            writes.push(env.HEMOCELL_KV.put(`case:${caseKey}:${bname}`, JSON.stringify(bdata)));
          }
        }
        await Promise.all(writes);

        const idxRaw = await env.HEMOCELL_KV.get('index:cases');
        const idxList: Array<{ case_key: string }> = idxRaw ? JSON.parse(idxRaw) : [];
        const updated = [payload.metrics as { case_key: string }, ...idxList.filter((x) => x.case_key !== caseKey)].slice(0, 48);
        await Promise.all([
          env.HEMOCELL_KV.put('index:cases', JSON.stringify(updated)),
          env.RATE_LIMIT_KV.put(rlKey, String(used + 1), { expirationTtl: 3900 }),
        ]);
      } catch {}

      return jsonResp(
        {
          status: 'ok',
          cached: false,
          backend: 'modal-hemocell-lbm-ibm-3d',
          case_key: caseKey,
          metrics: payload.metrics,
          urls: buildUrls(caseKey),
        },
        200,
        env
      );
    }

    return jsonResp({ error: 'Not found' }, 404, env);
  },
};
