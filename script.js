/* 数学工具 */
function factorial(n) {
  if (n <= 1) return 1;
  let r = 1;
  for (let i = 2; i <= n; i++) r *= i;
  return r;
}

function logGamma(z) {
  if (z < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * z)) - logGamma(1 - z);
  z -= 1;
  const g = 7;
  const c = [
    0.99999999999980993, 676.5203681218851, -1259.1392167224028,
    771.32342877765313, -176.61502916214059, 12.507343278686905,
    -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7,
  ];
  let x = c[0];
  for (let i = 1; i < g + 2; i++) x += c[i] / (z + i);
  const t = z + g + 0.5;
  return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x);
}

function gamma(z) {
  return Math.exp(logGamma(z));
}

function betaFn(a, b) {
  return Math.exp(logGamma(a) + logGamma(b) - logGamma(a + b));
}

/* 各分布 PMF / PDF */
const distributions = {
  poisson: {
    id: "poisson",
    name: "泊松分布 Poisson(λ)",
    formula: "P(X = k) = λᵏ e⁻λ / k!",
    desc: "描述单位时间（或空间）内随机事件发生次数的离散分布，常用于稀有事件建模。",
    discrete: true,
    params: [
      { key: "lambda", label: "λ（强度）", min: 0.5, max: 20, step: 0.5, value: 4 },
    ],
    presets: [
      { name: "默认（λ=4）", values: { lambda: 4 } },
      { name: "稀有事件（λ=1）", values: { lambda: 1 } },
      { name: "中等强度（λ=8）", values: { lambda: 8 } },
      { name: "繁忙场景（λ=15）", values: { lambda: 15 } },
    ],
    pmf(k, { lambda }) {
      if (k < 0) return 0;
      return (Math.pow(lambda, k) * Math.exp(-lambda)) / factorial(k);
    },
    stats({ lambda }) {
      return { 期望: lambda, 方差: lambda };
    },
    domain({ lambda }) {
      const maxK = Math.min(40, Math.ceil(lambda + 6 * Math.sqrt(lambda)));
      return { min: 0, max: maxK, step: 1 };
    },
  },

  uniform: {
    id: "uniform",
    name: "均匀分布 U(a, b)",
    formula: "f(x) = 1/(b−a)，a ≤ x ≤ b",
    desc: "在区间 [a, b] 上每个点被取到的可能性相同，是最简单的连续分布。",
    discrete: false,
    params: [
      { key: "a", label: "a（下界）", min: -5, max: 5, step: 0.5, value: 0 },
      { key: "b", label: "b（上界）", min: 0.5, max: 15, step: 0.5, value: 5 },
    ],
    presets: [
      { name: "默认 [0, 5]", values: { a: 0, b: 5 } },
      { name: "单位区间 [0, 1]", values: { a: 0, b: 1 } },
      { name: "对称 [-3, 3]", values: { a: -3, b: 3 } },
      { name: "宽区间 [-2, 10]", values: { a: -2, b: 10 } },
    ],
    pdf(x, { a, b }) {
      if (b <= a) return 0;
      return x >= a && x <= b ? 1 / (b - a) : 0;
    },
    stats({ a, b }) {
      if (b <= a) return { 期望: "—", 方差: "—" };
      const mean = (a + b) / 2;
      const variance = Math.pow(b - a, 2) / 12;
      return { 期望: mean, 方差: variance };
    },
    domain({ a, b }) {
      const pad = Math.max(1, (b - a) * 0.2);
      return { min: a - pad, max: b + pad, step: 0.05 };
    },
  },

  normal: {
    id: "normal",
    name: "正态分布 N(μ, σ²)",
    formula: "f(x) = (1/√(2πσ²)) exp(−(x−μ)²/(2σ²))",
    desc: "中心极限定理的核心分布，大量独立随机变量之和近似服从正态分布。",
    discrete: false,
    params: [
      { key: "mu", label: "μ（均值）", min: -5, max: 5, step: 0.25, value: 0 },
      { key: "sigma", label: "σ（标准差）", min: 0.3, max: 3, step: 0.1, value: 1 },
    ],
    presets: [
      { name: "标准正态 N(0,1)", values: { mu: 0, sigma: 1 } },
      { name: "右移 N(2, 1)", values: { mu: 2, sigma: 1 } },
      { name: "尖峰 N(0, 0.5)", values: { mu: 0, sigma: 0.5 } },
      { name: "扁平 N(0, 2.5)", values: { mu: 0, sigma: 2.5 } },
    ],
    pdf(x, { mu, sigma }) {
      const coef = 1 / (sigma * Math.sqrt(2 * Math.PI));
      return coef * Math.exp(-0.5 * Math.pow((x - mu) / sigma, 2));
    },
    stats({ mu, sigma }) {
      return { 期望: mu, 方差: sigma * sigma };
    },
    domain({ mu, sigma }) {
      return { min: mu - 4 * sigma, max: mu + 4 * sigma, step: 0.05 };
    },
  },

  gamma: {
    id: "gamma",
    name: "伽马分布 Gamma(α, β)",
    formula: "f(x) = βᵅ xᵅ⁻¹ e⁻βˣ / Γ(α)，x > 0（β 为速率）",
    desc: "等待 α 次独立指数事件的等待时间；与指数分布、卡方分布密切相关。",
    discrete: false,
    params: [
      { key: "alpha", label: "α（形状）", min: 0.5, max: 10, step: 0.5, value: 2 },
      { key: "beta", label: "β（速率）", min: 0.3, max: 5, step: 0.1, value: 1 },
    ],
    presets: [
      { name: "默认 (2, 1)", values: { alpha: 2, beta: 1 } },
      { name: "指数分布 (1, 1)", values: { alpha: 1, beta: 1 } },
      { name: "陡峭 (5, 2)", values: { alpha: 5, beta: 2 } },
      { name: "平缓 (1.5, 0.5)", values: { alpha: 1.5, beta: 0.5 } },
    ],
    pdf(x, { alpha, beta }) {
      if (x <= 0) return 0;
      const norm = Math.pow(beta, alpha) / gamma(alpha);
      return norm * Math.pow(x, alpha - 1) * Math.exp(-beta * x);
    },
    stats({ alpha, beta }) {
      return { 期望: alpha / beta, 方差: alpha / (beta * beta) };
    },
    domain({ alpha, beta }) {
      const mean = alpha / beta;
      const std = Math.sqrt(alpha) / beta;
      return { min: 0, max: mean + 4 * std, step: 0.05 };
    },
  },

  beta: {
    id: "beta",
    name: "β 分布 Beta(α, β)",
    formula: "f(x) = xᵅ⁻¹(1−x)ᵝ⁻¹ / B(α,β)，0 < x < 1",
    desc: "定义在 (0,1) 上的灵活分布，常用于贝叶斯推断中作为概率的概率先验。",
    discrete: false,
    params: [
      { key: "alpha", label: "α", min: 0.3, max: 8, step: 0.1, value: 2 },
      { key: "beta", label: "β", min: 0.3, max: 8, step: 0.1, value: 2 },
    ],
    presets: [
      { name: "对称 U 形 (0.5, 0.5)", values: { alpha: 0.5, beta: 0.5 } },
      { name: "对称钟形 (2, 2)", values: { alpha: 2, beta: 2 } },
      { name: "右偏 (2, 5)", values: { alpha: 2, beta: 5 } },
      { name: "左偏 (5, 2)", values: { alpha: 5, beta: 2 } },
    ],
    pdf(x, { alpha, beta }) {
      if (x <= 0 || x >= 1) return 0;
      const B = betaFn(alpha, beta);
      return (Math.pow(x, alpha - 1) * Math.pow(1 - x, beta - 1)) / B;
    },
    stats({ alpha, beta }) {
      const sum = alpha + beta;
      return {
        期望: alpha / sum,
        方差: (alpha * beta) / (sum * sum * (sum + 1)),
      };
    },
    domain() {
      return { min: 0, max: 1, step: 0.01 };
    },
  },

  chisquare: {
    id: "chisquare",
    name: "卡方分布 χ²(k)",
    formula: "f(x) = x^(k/2−1) e^(−x/2) / (2^(k/2) Γ(k/2))，x > 0",
    desc: "k 个独立标准正态随机变量平方和的分布，广泛用于假设检验与置信区间。",
    discrete: false,
    params: [
      { key: "k", label: "k（自由度）", min: 1, max: 30, step: 1, value: 5 },
    ],
    presets: [
      { name: "默认 k=5", values: { k: 5 } },
      { name: "k=1（单自由度）", values: { k: 1 } },
      { name: "k=10", values: { k: 10 } },
      { name: "k=20", values: { k: 20 } },
    ],
    pdf(x, { k }) {
      if (x <= 0) return 0;
      const half = k / 2;
      const norm = Math.pow(2, -half) / gamma(half);
      return norm * Math.pow(x, half - 1) * Math.exp(-x / 2);
    },
    stats({ k }) {
      return { 期望: k, 方差: 2 * k };
    },
    domain({ k }) {
      const mean = k;
      const std = Math.sqrt(2 * k);
      return { min: 0, max: mean + 4 * std, step: 0.05 };
    },
  },
};

const distOrder = ["poisson", "uniform", "normal", "gamma", "beta", "chisquare"];

let currentId = "poisson";
let paramValues = {};
let chart = null;
/** @type {Record<string, { slider: HTMLInputElement, number: HTMLInputElement, display: HTMLElement }>} */
let paramWidgets = {};

function getDist() {
  return distributions[currentId];
}

function initParamValues(dist, useDefaults = true) {
  if (useDefaults) {
    paramValues = {};
    dist.params.forEach((p) => {
      paramValues[p.key] = p.value;
    });
  }
}

function formatParam(v) {
  return Number.isInteger(v) ? String(v) : Number(v.toFixed(2));
}

function roundToStep(val, step) {
  const decimals = (String(step).split(".")[1] || "").length;
  const rounded = Math.round(val / step) * step;
  return Number(rounded.toFixed(decimals));
}

function clampParam(key, rawVal) {
  const dist = getDist();
  const p = dist.params.find((x) => x.key === key);
  if (!p) return rawVal;
  let val = roundToStep(Math.max(p.min, Math.min(p.max, rawVal)), p.step);

  if (dist.id === "uniform") {
    if (key === "a" && val >= paramValues.b) val = paramValues.b - p.step;
    if (key === "b" && val <= paramValues.a) val = paramValues.a + p.step;
  }
  return val;
}

function applyConstraintPass() {
  const dist = getDist();
  if (dist.id !== "uniform") return;
  const aDef = dist.params.find((x) => x.key === "a");
  const bDef = dist.params.find((x) => x.key === "b");
  if (paramValues.b <= paramValues.a) {
    paramValues.b = paramValues.a + bDef.step;
  }
  paramValues.a = clampParam("a", paramValues.a);
  paramValues.b = clampParam("b", paramValues.b);
}

function syncParamWidgets() {
  Object.keys(paramWidgets).forEach((key) => {
    const w = paramWidgets[key];
    const val = paramValues[key];
    w.slider.value = String(val);
    w.number.value = String(val);
    w.display.textContent = formatParam(val);
  });
}

function refreshView() {
  syncParamWidgets();
  updateStats();
  updateChart();
}

function setParam(key, rawVal, options = {}) {
  paramValues[key] = clampParam(key, rawVal);
  if (!options.skipConstraint) applyConstraintPass();
  refreshView();
}

function setAllParams(values) {
  const dist = getDist();
  dist.params.forEach((p) => {
    if (values[p.key] !== undefined) {
      paramValues[p.key] = clampParam(p.key, values[p.key]);
    }
  });
  applyConstraintPass();
  refreshView();
}

function resetToDefaults() {
  initParamValues(getDist(), true);
  document.getElementById("presetSelect").selectedIndex = 0;
  refreshView();
}

function randomizeParams() {
  const dist = getDist();
  dist.params.forEach((p) => {
    const steps = Math.floor((p.max - p.min) / p.step);
    const idx = Math.floor(Math.random() * (steps + 1));
    paramValues[p.key] = roundToStep(p.min + idx * p.step, p.step);
  });
  applyConstraintPass();
  document.getElementById("presetSelect").selectedIndex = 0;
  refreshView();
}

function buildDistSelect() {
  const select = document.getElementById("distSelect");
  select.innerHTML = "";
  distOrder.forEach((id) => {
    const opt = document.createElement("option");
    opt.value = id;
    opt.textContent = distributions[id].name;
    if (id === currentId) opt.selected = true;
    select.appendChild(opt);
  });
  select.onchange = () => selectDistribution(select.value);
}

function buildPresetSelect() {
  const select = document.getElementById("presetSelect");
  const dist = getDist();
  select.innerHTML = "";
  dist.presets.forEach((preset, i) => {
    const opt = document.createElement("option");
    opt.value = String(i);
    opt.textContent = preset.name;
    select.appendChild(opt);
  });
  select.onchange = () => {
    const idx = parseInt(select.value, 10);
    setAllParams(dist.presets[idx].values);
  };
}

function buildNav() {
  const nav = document.getElementById("distNav");
  nav.innerHTML = "";
  distOrder.forEach((id) => {
    const d = distributions[id];
    const btn = document.createElement("button");
    btn.type = "button";
    btn.className = "dist-btn" + (id === currentId ? " active" : "");
    btn.textContent = d.name.split(" ")[0];
    btn.dataset.id = id;
    btn.addEventListener("click", () => selectDistribution(id));
    nav.appendChild(btn);
  });
}

function syncNavAndSelect() {
  document.querySelectorAll(".dist-btn").forEach((btn) => {
    btn.classList.toggle("active", btn.dataset.id === currentId);
  });
  const distSelect = document.getElementById("distSelect");
  if (distSelect.value !== currentId) distSelect.value = currentId;
}

function buildControls(dist) {
  const container = document.getElementById("controls");
  container.innerHTML = "";
  paramWidgets = {};

  dist.params.forEach((p) => {
    const wrap = document.createElement("div");
    wrap.className = "control-group";

    const header = document.createElement("div");
    header.className = "control-group-header";
    const label = document.createElement("label");
    label.textContent = p.label;
    const display = document.createElement("span");
    display.className = "param-value";
    display.textContent = formatParam(paramValues[p.key]);
    header.appendChild(label);
    header.appendChild(display);

    const row = document.createElement("div");
    row.className = "param-row";

    const btnMinus = document.createElement("button");
    btnMinus.type = "button";
    btnMinus.className = "btn btn-step";
    btnMinus.textContent = "−";
    btnMinus.setAttribute("aria-label", `${p.label} 减小`);
    btnMinus.addEventListener("click", () => {
      setParam(p.key, paramValues[p.key] - p.step);
    });

    const slider = document.createElement("input");
    slider.type = "range";
    slider.min = p.min;
    slider.max = p.max;
    slider.step = p.step;
    slider.value = paramValues[p.key];
    slider.setAttribute("aria-label", `${p.label} 滑块`);
    slider.addEventListener("input", () => {
      setParam(p.key, parseFloat(slider.value));
    });

    const number = document.createElement("input");
    number.type = "number";
    number.min = p.min;
    number.max = p.max;
    number.step = p.step;
    number.value = paramValues[p.key];
    number.setAttribute("aria-label", `${p.label} 数值`);
    number.addEventListener("change", () => {
      const parsed = parseFloat(number.value);
      if (Number.isNaN(parsed)) {
        number.value = paramValues[p.key];
        return;
      }
      setParam(p.key, parsed);
    });

    const btnPlus = document.createElement("button");
    btnPlus.type = "button";
    btnPlus.className = "btn btn-step";
    btnPlus.textContent = "+";
    btnPlus.setAttribute("aria-label", `${p.label} 增大`);
    btnPlus.addEventListener("click", () => {
      setParam(p.key, paramValues[p.key] + p.step);
    });

    row.appendChild(btnMinus);
    row.appendChild(slider);
    row.appendChild(number);
    row.appendChild(btnPlus);

    wrap.appendChild(header);
    wrap.appendChild(row);
    container.appendChild(wrap);

    paramWidgets[p.key] = { slider, number, display };
  });
}

function computeData(dist) {
  const domain = dist.domain(paramValues);
  const labels = [];
  const values = [];
  const fn = dist.discrete ? dist.pmf.bind(dist) : dist.pdf.bind(dist);

  if (dist.discrete) {
    for (let k = domain.min; k <= domain.max; k++) {
      labels.push(String(k));
      values.push(fn(k, paramValues));
    }
  } else {
    for (let x = domain.min; x <= domain.max; x += domain.step) {
      labels.push(x.toFixed(2));
      values.push(fn(x, paramValues));
    }
  }
  return { labels, values, discrete: dist.discrete };
}

function updateInfo(dist) {
  document.getElementById("distTitle").textContent = dist.name;
  document.getElementById("distFormula").textContent = dist.formula;
  document.getElementById("distDesc").textContent = dist.desc;
}

function updateStats() {
  const dist = getDist();
  const stats = dist.stats(paramValues);
  const container = document.getElementById("stats");
  container.innerHTML = "";
  Object.entries(stats).forEach(([key, val]) => {
    const el = document.createElement("div");
    el.className = "stat-item";
    const display = typeof val === "number" ? val.toFixed(4) : val;
    el.innerHTML = `<span>${key}</span><strong>${display}</strong>`;
    container.appendChild(el);
  });
}

function updateChart() {
  const dist = getDist();
  const { labels, values, discrete } = computeData(dist);

  if (chart) chart.destroy();

  const ctx = document.getElementById("distChart").getContext("2d");
  chart = new Chart(ctx, {
    type: discrete ? "bar" : "line",
    data: {
      labels,
      datasets: [
        {
          label: discrete ? "P(X = k)" : "f(x)",
          data: values,
          backgroundColor: discrete
            ? "rgba(94, 234, 212, 0.55)"
            : "rgba(94, 234, 212, 0.12)",
          borderColor: "#5eead4",
          borderWidth: discrete ? 1 : 2,
          fill: !discrete,
          tension: 0.2,
          pointRadius: 0,
        },
      ],
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      animation: { duration: 280 },
      plugins: {
        legend: { display: false },
        tooltip: {
          callbacks: {
            label(ctx) {
              const y = ctx.parsed.y;
              return `${discrete ? "P" : "f"} = ${y.toExponential(4)}`;
            },
          },
        },
      },
      scales: {
        x: {
          title: {
            display: true,
            text: discrete ? "k" : "x",
            color: "#8ba3be",
          },
          ticks: { color: "#8ba3be", maxTicksLimit: discrete ? 20 : 12 },
          grid: { color: "rgba(45, 63, 86, 0.5)" },
        },
        y: {
          title: {
            display: true,
            text: discrete ? "概率质量" : "概率密度",
            color: "#8ba3be",
          },
          ticks: { color: "#8ba3be" },
          grid: { color: "rgba(45, 63, 86, 0.5)" },
          beginAtZero: true,
        },
      },
    },
  });
}

function selectDistribution(id) {
  currentId = id;
  const dist = distributions[id];
  initParamValues(dist, true);
  updateInfo(dist);
  buildDistSelect();
  buildPresetSelect();
  buildControls(dist);
  syncNavAndSelect();
  refreshView();
}

function bindGlobalButtons() {
  document.getElementById("btnReset").addEventListener("click", resetToDefaults);
  document.getElementById("btnRandom").addEventListener("click", randomizeParams);
  document.getElementById("btnRefresh").addEventListener("click", refreshView);
}

function init() {
  buildNav();
  buildDistSelect();
  bindGlobalButtons();
  selectDistribution(currentId);
}

init();
