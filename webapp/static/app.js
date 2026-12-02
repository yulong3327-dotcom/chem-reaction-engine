"use strict";

const $ = id => document.getElementById(id);
const form = $("reaction-form");
const materials = $("materials");
const result = $("result");
const emptyResult = $("empty-result");
const submit = $("predict-button");
const status = $("status");
const subscriptDigits = "₀₁₂₃₄₅₆₇₈₉";
const field = (row, name) => row.querySelector(`[name="${name}"]`);
const normalize = text => text.trim().normalize("NFKC");
const rows = () => [...materials.querySelectorAll(".material-row")];
let activeRequest = 0;
let history = [];

function node(tag, className, text) {
  const element = document.createElement(tag);
  if (className) element.className = className;
  if (text !== undefined) element.textContent = text;
  return element;
}

function chemicalText(element, text) {
  const suffix = String(text).match(/(?:\((?:aq|s|l|g)\))?[↑↓]?$/)[0];
  const formula = suffix ? text.slice(0, -suffix.length) : text;
  const charge = formula.match(/\^(\d*[+\-])$/)
    || formula.match(/^(?:\d*)[A-Z][a-z]?(\d*[+\-])$/)
    || formula.match(/([+\-])$/);
  const body = charge ? formula.slice(0, -charge[1].length).replace(/\^$/, "") : formula;
  const parts = body.replace(/(?<=[A-Za-z)\]\d])\.(?=\d*[A-Z])/g, "·")
    .split(/((?<=[A-Za-z)\]])\d+)/g);
  for (const [index, part] of parts.entries()) {
    if (index % 2) element.append(node("sub", "", part));
    else element.append(part);
  }
  if (charge) element.append(node("sup", "", charge[1].replace("-", "−")));
  if (suffix) element.append(suffix);
  return element;
}

function chemicalEquation(text) {
  const row = node("div", "equation-line");
  const operator = /\s+(?:=([^=]*)=|[=→⇌⇄⇋])\s+/.exec(text);
  if (!operator) return chemicalText(row, text);

  const [, condition] = operator;
  const symbol = condition === undefined ? operator[0].trim() : "=";
  const left = text.slice(0, operator.index);
  const right = text.slice(operator.index + operator[0].length);
  const connector = node("span", "equation-connector");
  if (condition) {
    const label = node("span", "equation-condition");
    const conditions = condition.split(/(\s*,\s*)/);
    conditions.forEach((value, i) => {
      if (i % 2) label.append(", ");
      else chemicalText(label, value);
    });
    connector.append(label);
  }
  connector.append(symbol);

  for (const [sideIndex, side] of [left, right].entries()) {
    if (sideIndex) row.append(" ", connector, " ");
    for (const [index, term] of side.split(/\s+\+\s+/).entries()) {
      if (index) row.append(" ", node("span", "equation-plus", "+"), " ");
      row.append(chemicalText(node("span", "equation-term"), term));
    }
  }
  return row;
}

function normalizeFormula(text) {
  return normalize(text.replace(/[⁰¹²³⁴⁵⁶⁷⁸⁹]*[⁺⁻]/g, charge => {
    const digits = "⁰¹²³⁴⁵⁶⁷⁸⁹";
    return "^" + [...charge].map(char => digits.includes(char) ? digits.indexOf(char) : (char === "⁺" ? "+" : "-")).join("");
  }));
}

function invalidate() {
  activeRequest += 1;
  submit.disabled = false;
  submit.textContent = "预测产物";
  result.setAttribute("aria-busy", "false");
  status.textContent = "";
  result.replaceChildren();
  emptyResult.hidden = false;
}

function updateRows() {
  const all = rows();
  for (const [index, row] of all.entries()) {
    const indexLabel = row.querySelector(".material-index, .row-index, .material-label");
    if (indexLabel) indexLabel.textContent = `物质 ${index + 1}`;
    const remove = row.querySelector(".remove-material");
    remove.disabled = all.length === 1;
    remove.setAttribute("aria-label", `移除物质 ${index + 1}`);
  }
  const count = all.filter(row => field(row, "formula").value.trim()).length;
  $("ratio").disabled = count !== 2;
  $("condition").disabled = count !== 1;
  $("medium").disabled = count === 1;
}

function addMaterial(values = {}) {
  const row = $("material-template").content.firstElementChild.cloneNode(true);
  for (const name of ["formula", "concentration", "amount"]) {
    field(row, name).value = values[name] || "";
  }
  materials.append(row);
  if (values.concentration || values.amount) {
    const details = field(row, "concentration").closest("details");
    if (details) details.open = true;
  }
  updateRows();
  return row;
}

function loadForm(data) {
  form.reset();
  materials.replaceChildren();
  for (const values of data.materials) addMaterial(values);
  for (const name of ["temperature", "medium", "condition", "ratio"]) {
    if (data[name]) $(name).value = data[name];
  }
  if (data.temperature || data.medium || data.condition || data.ratio) {
    const details = $("temperature").closest("details");
    if (details) details.open = true;
  }
  updateRows();
  invalidate();
}

function collectMaterials() {
  return rows().flatMap(row => {
    const formula = normalizeFormula(field(row, "formula").value);
    if (!formula) return [];
    const values = {formula};
    for (const name of ["concentration", "amount"]) {
      if (field(row, name).value) values[name] = field(row, name).value;
    }
    return [values];
  });
}

async function request(route, payload) {
  if (window.chemRequest) return window.chemRequest(route, payload);
  const response = await fetch(`/api/${route}`, payload === undefined ? undefined : {
    method: "POST",
    headers: {"Content-Type": "application/json"},
    body: JSON.stringify(payload)
  });
  if (!response.ok && response.status !== 400) throw new Error("预测服务暂时无法使用，请重试。");
  return response.json();
}

function banner(kind, title, detail) {
  const element = node("div", `banner ${kind}`);
  element.append(node("strong", "", title));
  if (detail) element.append(node("p", "", detail));
  return element;
}

function equation(eq, title) {
  const section = node("div", "step");
  if (title) section.append(node("h4", "", title));
  const block = node("div", "eq");
  block.append(chemicalEquation(eq.text));
  const copy = node("button", "copy", "复制");
  copy.type = "button";
  copy.onclick = async () => {
    try {
      await navigator.clipboard.writeText(eq.text);
      copy.textContent = "已复制";
    } catch {
      copy.textContent = "复制失败";
    }
    setTimeout(() => { copy.textContent = "复制"; }, 1400);
  };
  block.append(copy);
  section.append(block);
  if (eq.ionic) {
    const ionic = node("div", "ionic");
    ionic.append(node("span", "lead", "净离子方程式"), chemicalEquation(eq.ionic));
    section.append(ionic);
  }
  if (eq.notes?.length) {
    const notes = node("ul", "notes");
    eq.notes.forEach(note => notes.append(node("li", "", note)));
    section.append(notes);
  }
  return section;
}

function renderPrediction(data) {
  result.replaceChildren();
  if (data.error) {
    result.append(banner("err", "请检查输入", data.error));
    return;
  }
  if (!data.can_react) {
    result.append(banner("neutral", "未预测到反应", data.reason));
    return;
  }
  if (data.ambiguous) {
    result.append(banner("warn", "产物取决于反应条件", "可补充用量、浓度或反应条件，比较下列结果。"));
  }
  for (const [index, branch] of data.branches.entries()) {
    const section = node("article", "result-card");
    const title = data.branches.length > 1 ? `条件 ${index + 1}` : "预测产物";
    section.append(node("h3", "", title));
    const assumptions = Object.entries(branch.assumed || {});
    if (assumptions.length || branch.description) {
      const head = node("div", "branch-head");
      for (const [key, value] of assumptions) head.append(node("span", "assume", `${key} ${value}`));
      if (branch.description) head.append(node("p", "meta", branch.description));
      section.append(head);
    }
    if (!branch.reacts) {
      section.append(banner("neutral", "此条件下未预测到反应"));
      result.append(section);
      continue;
    }
    const equations = branch.overall ? [branch.overall] : branch.steps;
    const products = new Map(equations.flatMap(eq => eq.products || []).map(product => [product.formula, product]));
    if (products.size) {
      const list = node("ul", "products product-list");
      for (const {formula, coefficient} of products.values()) {
        const item = node("li", "product");
        if (equations.length === 1 && coefficient > 1) item.append(`${coefficient} `);
        list.append(chemicalText(item, formula));
      }
      section.append(list);
    }
    if (branch.overall) section.append(equation(branch.overall, "总反应"));
    branch.steps.forEach((eq, step) => section.append(
      equation(eq, branch.steps.length > 1 ? `步骤 ${step + 1}` : undefined)
    ));
    result.append(section);
  }
}

function labelFor(payload) {
  return payload.materials.map(({formula}) => formula.replace(/(?<=[A-Za-z)\]])\d+/g,
    digits => [...digits].map(digit => subscriptDigits[Number(digit)]).join(""))).join(" + ");
}

function renderHistory() {
  const list = $("history-list");
  list.replaceChildren();
  for (const payload of history) {
    const button = node("button", "example", labelFor(payload));
    button.type = "button";
    button.onclick = () => { loadForm(payload); form.requestSubmit(); };
    list.append(button);
  }
  $("history").hidden = !history.length;
}

function remember(payload) {
  const signature = JSON.stringify(payload);
  history = [payload, ...history.filter(item => JSON.stringify(item) !== signature)].slice(0, 8);
  try { localStorage.setItem("chem-products-history", JSON.stringify(history)); } catch {}
  renderHistory();
}

form.addEventListener("submit", async event => {
  event.preventDefault();
  const payload = {
    materials: collectMaterials(),
    temperature: $("temperature").value,
    medium: $("medium").disabled ? "" : $("medium").value,
    condition: $("condition").disabled ? "" : $("condition").value,
    ratio: $("ratio").disabled ? "" : normalize($("ratio").value)
  };
  if (!payload.materials.length) {
    status.textContent = "请先填写至少一种物质的化学式。";
    field(rows()[0], "formula").focus();
    return;
  }
  const current = ++activeRequest;
  submit.disabled = true;
  submit.textContent = "预测中…";
  result.replaceChildren();
  result.setAttribute("aria-busy", "true");
  emptyResult.hidden = true;
  status.textContent = window.chemReady ? "正在准备浏览器引擎…" : "正在计算产物…";
  try {
    if (window.chemReady) await window.chemReady();
    if (current !== activeRequest) return;
    status.textContent = "正在计算产物…";
    const data = await request("predict_products", payload);
    if (current !== activeRequest) return;
    if (data.engine_version) $("engine-version").textContent = `引擎 V${data.engine_version}`;
    renderPrediction(data);
    status.textContent = data.error ? "预测请求有误。" : "预测完成。";
    if (!data.error) remember(payload);
  } catch (error) {
    if (current !== activeRequest) return;
    result.replaceChildren(banner("err", "预测失败", error.message));
    status.textContent = "预测失败。";
  } finally {
    if (current === activeRequest) {
      submit.disabled = false;
      submit.textContent = "预测产物";
      result.setAttribute("aria-busy", "false");
      result.focus({preventScroll: true});
      if (matchMedia("(max-width: 760px)").matches) result.scrollIntoView({block: "start"});
    }
  }
});

form.addEventListener("input", event => {
  if (event.target === $("bulk-formulas")) return;
  updateRows();
  invalidate();
});
materials.addEventListener("click", event => {
  const button = event.target.closest(".remove-material");
  if (!button) return;
  const row = button.closest(".material-row");
  const focusRow = row.nextElementSibling || row.previousElementSibling;
  row.remove();
  updateRows();
  invalidate();
  if (focusRow) field(focusRow, "formula").focus();
});
$("add-material").onclick = () => field(addMaterial(), "formula").focus();
$("reset-form").onclick = () => {
  loadForm({materials: [{}, {}]});
  field(rows()[0], "formula").focus();
};

$("apply-bulk").onclick = () => {
  const formulas = $("bulk-formulas").value
    .split(/[\r\n,，、;；]|(?<!\^\d*)[+＋]/u)
    .map(normalizeFormula).filter(Boolean);
  if (!formulas.length) {
    status.textContent = "请先粘贴化学式。";
    $("bulk-formulas").focus();
    return;
  }
  const existing = collectMaterials();
  materials.replaceChildren();
  for (const entry of [...existing, ...formulas.map(formula => ({formula}))]) addMaterial(entry);
  $("bulk-formulas").value = "";
  invalidate();
  const details = $("bulk-formulas").closest("details");
  if (details) details.open = false;
  field(rows()[existing.length], "formula").focus();
};

const examples = [
  ["生成沉淀", {materials: [{formula: "BaCl2"}, {formula: "Na2SO4"}]}],
  ["酸碱中和", {materials: [{formula: "HCl"}, {formula: "NaOH"}]}],
  ["单物质分解", {materials: [{formula: "NaHCO3"}], temperature: "加热"}],
  ["多物质混合", {materials: [{formula: "AgNO3"}, {formula: "NaCl"}, {formula: "KNO3"}]}],
  ["用量改变产物", {materials: [{formula: "AlCl3"}, {formula: "NaOH", amount: "过量"}]}]
];
for (const [label, payload] of examples) {
  const button = node("button", "example", label);
  button.type = "button";
  button.title = labelFor(payload);
  button.onclick = () => { loadForm(payload); form.requestSubmit(); };
  $("examples").append(button);
}

const reagentSearch = $("reagent-search");
const reagentCategories = $("reagent-categories");
const reagentList = $("reagent-list");
const reagentCount = $("reagent-count");
const reagentSelection = $("reagent-selection");
const reagentMore = $("reagent-more");
const reagentPageSize = 12;
let reagents = [];
let reagentCategory = "";
let visibleReagents = reagentPageSize;

function addReagent(entry) {
  let row = rows().find(candidate => !field(candidate, "formula").value.trim());
  if (!row) row = addMaterial();
  field(row, "formula").value = entry.formula;
  field(row, "concentration").value = entry.concentration || "";
  field(row, "amount").value = "";
  if (entry.concentration) {
    const details = field(row, "concentration").closest("details");
    if (details) details.open = true;
  }
  updateRows();
  invalidate();
  reagentSelection.textContent = `已将${entry.name}填入物质 ${rows().indexOf(row) + 1}。`;
}

function renderReagentCategories() {
  const categories = ["", ...new Set(reagents.map(entry => entry.category).filter(Boolean))];
  for (const category of categories) {
    const button = node("button", "button button-outline", category || "全部");
    button.type = "button";
    button.setAttribute("aria-controls", "reagent-list");
    button.setAttribute("aria-pressed", String(category === reagentCategory));
    button.onclick = () => {
      reagentCategory = category;
      for (const filter of reagentCategories.children) {
        filter.setAttribute("aria-pressed", String(filter === button));
      }
      visibleReagents = reagentPageSize;
      renderReagents();
      reagentList.scrollTop = 0;
    };
    reagentCategories.append(button);
  }
}

function renderReagents() {
  const term = normalize(reagentSearch.value).toLowerCase();
  const matches = reagents.filter(entry =>
    (!reagentCategory || entry.category === reagentCategory) &&
    [entry.name, entry.identifier, entry.formula].some(value => value && normalize(value).toLowerCase().includes(term))
  );
  reagentList.replaceChildren();
  reagentCount.textContent = term || reagentCategory ? `${matches.length} 条匹配` : `${reagents.length} 条试剂`;
  for (const entry of matches.slice(0, visibleReagents)) {
    const button = node("button", "reagent-item");
    button.type = "button";
    button.setAttribute("aria-label", `添加 ${entry.name}`);
    button.append(chemicalText(node("span", "reagent-formula"), entry.formula));
    button.append(node("span", "reagent-name", entry.name));
    button.onclick = () => addReagent(entry);
    reagentList.append(button);
  }
  if (!matches.length) reagentList.append(node("p", "meta", "没有匹配的试剂。"));
  reagentMore.hidden = matches.length <= visibleReagents;
}

reagentMore.addEventListener("click", () => {
  const offset = visibleReagents;
  visibleReagents += reagentPageSize;
  renderReagents();
  reagentList.children[offset]?.focus();
});
reagentSearch.addEventListener("input", () => {
  visibleReagents = reagentPageSize;
  if (reagents.length) renderReagents();
  reagentList.scrollTop = 0;
});
async function loadReagents() {
  try {
    const response = await fetch("./reagents.json");
    if (!response.ok) throw new Error("试剂库暂时无法加载");
    ({materials: reagents} = await response.json());
    renderReagentCategories();
    renderReagents();
  } catch {
    reagentCount.textContent = "试剂库加载失败，请刷新重试。";
  }
}

loadForm({materials: [{}, {}]});
try {
  const current = localStorage.getItem("chem-products-history");
  if (current) {
    const saved = JSON.parse(current);
    if (Array.isArray(saved)) history = saved.filter(item => Array.isArray(item?.materials)).slice(0, 8);
  } else {
    const legacy = JSON.parse(localStorage.getItem("chem-hist") || "[]");
    if (Array.isArray(legacy)) {
      history = legacy.flatMap(({payload}) => {
        if (!payload) return [];
        const {formula, a, b, extra, concentration, amounts, temperature, medium, condition, ratio} = payload;
        const formulas = (formula ? [formula] : [a, b, ...(Array.isArray(extra) ? extra : [])])
          .filter(value => typeof value === "string" && value.trim());
        if (!formulas.length) return [];
        return [{materials: formulas.map(value => ({
          formula: value, concentration: concentration?.[value], amount: amounts?.[value]
        })), temperature, medium, condition, ratio}];
      }).slice(0, 8);
    }
  }
} catch {}
renderHistory();
loadReagents();
