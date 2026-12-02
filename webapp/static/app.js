"use strict";

const $ = id => document.getElementById(id);
const form = $("reaction-form");
const materials = $("materials");
const result = $("result");
const emptyResult = $("empty-result");
const submit = $("predict-button");
const status = $("status");
const keyboard = $("chem-keyboard");
const ratioField = $("ratio");
const subscriptDigits = "₀₁₂₃₄₅₆₇₈₉";
const superscriptDigits = "⁰¹²³⁴⁵⁶⁷⁸⁹";
const atomCounts = /((?<=[A-Za-z)\]])\d+)/g;
const explicitCharge = /\^(\d*[+-])$/;
const polyatomicGroups = new Set([
  "OH", "SO4", "NO3", "CO3", "HCO3", "SO3", "PO4", "NH4", "ClO", "AlO2", "SiO3", "SCN", "MnO4", "Cr2O7"
]);
const field = (row, name) => row.querySelector(`[name="${name}"]`);
const normalize = text => text.trim().normalize("NFKC");
const rows = () => [...materials.querySelectorAll(".material-row")];
const hasFormula = row => Boolean(field(row, "formula").value.trim());
let activeRequest = 0;
let history = [];
let activeFormula = null;
let replacementTarget = null;
let previousGroup = null;
let ratioInputs = [];

function node(tag, className, text) {
  const element = document.createElement(tag);
  if (className) element.className = className;
  if (text !== undefined) element.textContent = text;
  return element;
}

function chemicalParts(text) {
  const suffix = text.match(/(?:\((?:aq|s|l|g)\))?[↑↓]?$/)[0];
  const formula = suffix ? text.slice(0, -suffix.length) : text;
  const charge = formula.match(explicitCharge)
    || formula.match(/^(?:\d*)[A-Z][a-z]?(\d*[+\-])$/)
    || formula.match(/([+\-])$/);
  const body = charge ? formula.slice(0, -charge[1].length) : formula;
  return {body, charge: charge?.[1] || "", suffix};
}

function chemicalText(element, text) {
  const {body, charge, suffix} = chemicalParts(String(text));
  const parts = body.replace(/(?<=[A-Za-z)\]\d])\.(?=\d*[A-Z])/g, "·").split(atomCounts);
  for (const [index, part] of parts.entries()) {
    if (index % 2) element.append(node("sub", "", part));
    else element.append(part);
  }
  if (charge) element.append(node("sup", "", charge.replace("-", "−")));
  if (suffix) element.append(suffix);
  return element;
}

function chemicalEquation(text, labelText = "") {
  const row = node("div", "equation-line");
  const operator = /\s+(?:=([^=]*)=|[=→⇌⇄⇋])\s+/.exec(text);
  if (!operator) return chemicalText(row, text);

  const [, embeddedCondition] = operator;
  const condition = labelText || embeddedCondition;
  const symbol = embeddedCondition === undefined ? operator[0].trim() : "=";
  const left = text.slice(0, operator.index);
  const right = text.slice(operator.index + operator[0].length);
  const connector = node("span", "equation-connector");
  if (condition) {
    const label = node("span", "equation-condition");
    const conditions = condition.split(/(\s*[,、]\s*)/);
    conditions.forEach((value, i) => {
      if (i % 2) label.append("、");
      else chemicalText(label, value);
    });
    connector.append(label);
  }
  connector.append(node("span", condition && symbol === "=" ? "equation-equals" : "", symbol));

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
  return text.replace(/[⁰¹²³⁴⁵⁶⁷⁸⁹]+[⁺⁻+-]?|[⁺⁻]/g, charge => `^${charge.normalize("NFKC").replace(/−/g, "-")}`)
    .normalize("NFKC").replace(/[・•‧∙⋅.]/g, "·").replace(/−/g, "-");
}

function displayFormula(text) {
  const {body, charge, suffix} = chemicalParts(normalizeFormula(text));
  const formula = body.replace(atomCounts, digits => digits.replace(/\d/g, digit => subscriptDigits[digit]));
  const superscript = charge.replace(/\d/g, digit => superscriptDigits[digit]).replace("+", "⁺").replace("-", "⁻");
  return formula + superscript + suffix;
}

function formatFormulaInput(input) {
  const original = input.value;
  const value = displayFormula(original);
  if (original === value) return;
  const normalized = original.normalize("NFKC");
  const {body, charge} = chemicalParts(normalized);
  const caretIndex = charge && normalized[body.length] === "^" ? body.length : -1;
  // Subscripts and superscripts use one character each. An explicit charge drops its caret marker.
  const position = offset => {
    const normalizedOffset = original.slice(0, offset).normalize("NFKC").length;
    return caretIndex >= 0 && normalizedOffset > caretIndex ? normalizedOffset - 1 : normalizedOffset;
  };
  const start = position(input.selectionStart);
  const end = position(input.selectionEnd);
  const direction = input.selectionDirection;
  input.value = value;
  input.setSelectionRange(start, end, direction);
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
  if (!activeFormula || !materials.contains(activeFormula)) {
    activeFormula = all.length ? field(all[0], "formula") : null;
  }
  const filled = all.filter(hasFormula);
  const count = filled.length;
  for (const [index, row] of all.entries()) {
    const indexLabel = row.querySelector(".material-index");
    if (indexLabel) indexLabel.textContent = `反应物 ${index + 1}`;
    const formula = field(row, "formula");
    formula.setAttribute("aria-label", `反应物 ${index + 1} 化学式`);
    row.dataset.active = String(formula === activeFormula);
    const separator = row.querySelector(".material-separator");
    if (separator) separator.hidden = index === 0;
    const remove = row.querySelector(".remove-material");
    remove.hidden = all.length === 1;
    remove.setAttribute("aria-label", `移除反应物 ${index + 1}`);
    field(row, "amount").disabled = count !== 2 || !hasFormula(row);
  }
  const currentRatioInputs = filled.map(row => {
    const input = field(row, "formula");
    return {input, value: input.value.trim()};
  });
  if (count !== ratioInputs.length || currentRatioInputs.some(({input, value}, index) => {
    return input !== ratioInputs[index].input || value !== ratioInputs[index].value;
  })) {
    ratioField.value = "";
  }
  ratioInputs = currentRatioInputs;
  ratioField.disabled = count < 2;
  ratioField.placeholder = count > 2 ? `如 ${filled.map(() => "1").join(":")}` : "如 2:1";
  const ratioHint = $("ratio-hint");
  if (ratioHint) {
    ratioHint.replaceChildren();
    if (count >= 2) {
      ratioHint.append("顺序：");
      filled.forEach((row, index) => {
        if (index) ratioHint.append(" : ");
        ratioHint.append(chemicalText(node("span"), normalizeFormula(field(row, "formula").value.trim())));
      });
      if (count > 2) ratioHint.append("。按所得方程式判断限制反应物。");
    } else {
      ratioHint.textContent = "填写至少两种反应物后可指定计量比。";
    }
  }
  $("condition").disabled = count !== 1;
  $("medium").disabled = count === 0;
  updateKeyboard();
}

function addMaterial(values = {}) {
  const row = $("material-template").content.firstElementChild.cloneNode(true);
  for (const name of ["formula", "concentration", "amount"]) {
    field(row, name).value = name === "formula"
      ? displayFormula(values[name] || "")
      : values[name] || "";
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
  activeFormula = replacementTarget = previousGroup = null;
  ratioInputs = [];
  for (const values of data.materials) addMaterial(values);
  while (rows().length < 2) addMaterial();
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
    const formula = normalizeFormula(field(row, "formula").value).trim().replace(/·/g, ".");
    if (!formula) return [];
    const values = {formula};
    for (const name of ["concentration", "amount"]) {
      const input = field(row, name);
      if (!input.disabled && input.value) values[name] = input.value;
    }
    return [values];
  });
}

function updateKeyboard() {
  if (!keyboard) return;
  const all = rows();
  const index = all.findIndex(row => field(row, "formula") === activeFormula);
  const counter = $("keyboard-current");
  const label = index < 0 ? "" : `正在编辑第 ${index + 1} 格，共 ${all.length} 格`;
  if (counter.textContent !== label) counter.textContent = label;
  const preview = $("keyboard-preview");
  preview.replaceChildren();
  const value = activeFormula?.value.trim();
  if (value) chemicalText(preview, normalizeFormula(value));
  else preview.textContent = "此格为空";
  keyboard.querySelector('[data-action="prev"]').disabled = index <= 0;
  keyboard.querySelector('[data-action="next"]').disabled = index === all.length - 1;
}

function setActive(input, focus = true) {
  if (!input) return;
  if (activeFormula !== input) {
    previousGroup = null;
    replacementTarget = null;
    activeFormula = input;
  }
  if (focus) input.focus({preventScroll: true});
  updateRows();
}

function formulaChanged() {
  updateRows();
  invalidate();
}

function moveSlot(offset) {
  const all = rows();
  const index = all.findIndex(row => field(row, "formula") === activeFormula);
  const target = all[index + offset];
  previousGroup = replacementTarget = null;
  if (target) setActive(field(target, "formula"));
}

function advanceSlot() {
  const all = rows();
  const index = all.findIndex(row => field(row, "formula") === activeFormula);
  const nextEmpty = all.slice(index + 1).find(row => !hasFormula(row));
  previousGroup = replacementTarget = null;
  if (nextEmpty) setActive(field(nextEmpty, "formula"));
  else if (index < all.length - 1) setActive(field(all[index + 1], "formula"));
  else if (activeFormula?.value.trim()) setActive(field(addMaterial(), "formula"));
}

function insertKey(key, focus) {
  const input = activeFormula;
  if (!input) return;
  key = normalizeFormula(key);
  const start = input.selectionStart;
  const end = input.selectionEnd;
  const group = previousGroup;
  replacementTarget = previousGroup = null;
  if (/^[2-6]$/.test(key) && group?.input === input && start === end && start === group.end
      && normalizeFormula(input.value.slice(group.start, group.end)) === group.key) {
    const alreadyWrapped = input.value[group.start - 1] === "(" && input.value[group.end] === ")";
    if (alreadyWrapped) input.setRangeText(key, end + 1, end + 1, "end");
    else input.setRangeText(`(${group.key})${key}`, group.start, end, "end");
  } else {
    input.setRangeText(key, start, end, "end");
    if (polyatomicGroups.has(key)) previousGroup = {input, key, start, end: start + key.length};
  }
  formatFormulaInput(input);
  if (focus) input.focus({preventScroll: true});
  formulaChanged();
}

function editActive(action, focus) {
  const input = activeFormula;
  if (!input) return;
  previousGroup = replacementTarget = null;
  const start = input.selectionStart;
  const end = input.selectionEnd;
  if (action === "backspace") {
    const left = start === end ? Math.max(0, start - 1) : start;
    input.setRangeText("", left, end, "end");
  } else {
    input.value = "";
    const row = input.closest(".material-row");
    field(row, "concentration").value = "";
    field(row, "amount").value = "";
  }
  formatFormulaInput(input);
  if (focus) input.focus({preventScroll: true});
  formulaChanged();
}

function resetForm() {
  loadForm({materials: [{}, {}]});
  setActive(field(rows()[0], "formula"));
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

function equation(eq, title, inferredLabel = "") {
  const section = node("div", "step");
  if (title) section.append(node("h4", "", title));
  const block = node("div", "eq");
  const label = eq.label || inferredLabel;
  block.append(chemicalEquation(eq.text, label));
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
    ionic.append(node("span", "lead", "净离子方程式"), chemicalEquation(eq.ionic, label));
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
  const partial = data.status === "partial";
  if (partial) result.append(banner("warn", "仅确认局部反应", data.reason));
  if (!data.can_react && !partial) {
    const title = {
      no_reaction: "当前条件下不反应",
      insufficient_conditions: "反应条件不足",
      unsupported: "当前规则无法完成预测",
    }[data.status] || "未预测到反应";
    result.append(banner("neutral", title, data.reason));
    return;
  }
  if (data.ambiguous) {
    result.append(banner("warn", "产物取决于反应条件", "可补充用量、浓度或反应条件，比较下列结果。"));
  }
  for (const [index, branch] of data.branches.entries()) {
    const section = node("article", "result-card");
    const title = data.branches.length > 1 ? `条件 ${index + 1}` : partial ? "已确认的步骤" : "预测产物";
    section.append(node("h3", "", title));
    const assumptions = Object.entries(branch.assumed || {});
    if (assumptions.length || branch.description) {
      const head = node("div", "branch-head");
      for (const [key, value] of assumptions) head.append(node("span", "assume", `${key} ${value}`));
      if (branch.description) head.append(node("p", "meta", branch.description));
      section.append(head);
    }
    if (!branch.reacts) {
      section.append(banner("neutral", branch.confirmed_no_reaction ? "此条件下不反应" : "此条件下暂无预测"));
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
    if (branch.stoichiometry?.limiting?.length) {
      const limiting = node("p", "hint limiting-reagents");
      limiting.append("按此方程式的限制反应物：");
      branch.stoichiometry.limiting.forEach((formula, index) => {
        if (index) limiting.append("、");
        limiting.append(chemicalText(node("span"), formula));
      });
      section.append(limiting);
    } else if (branch.ratio_note) {
      section.append(node("p", "hint limiting-reagents", branch.ratio_note));
    }
    const inferredLabel = ["温度", "介质", "反应条件"]
      .map(key => branch.assumed?.[key])
      .filter(value => value && value !== "水溶液" && value !== "常温")
      .join("、");
    if (branch.overall) section.append(equation(branch.overall, "总反应", inferredLabel));
    branch.steps.forEach((eq, step) => section.append(
      equation(eq, branch.steps.length > 1 ? `步骤 ${step + 1}` : undefined,
        branch.steps.length === 1 ? inferredLabel : "")
    ));
    result.append(section);
  }
}

function labelFor(payload) {
  return payload.materials.map(({formula}) => displayFormula(formula)).join(" + ");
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
  previousGroup = replacementTarget = null;
  const payload = {
    materials: collectMaterials(),
    temperature: $("temperature").value,
    medium: $("medium").disabled ? "" : $("medium").value,
    condition: $("condition").disabled ? "" : $("condition").value,
    ratio: ratioField.disabled ? "" : normalize(ratioField.value)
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
  if (event.target.matches('input[name="formula"]')) {
    if (event.isComposing) return;
    previousGroup = replacementTarget = null;
    activeFormula = event.target;
    formatFormulaInput(event.target);
  }
  formulaChanged();
});
materials.addEventListener("compositionend", event => {
  if (!event.target.matches('input[name="formula"]')) return;
  previousGroup = replacementTarget = null;
  activeFormula = event.target;
  formatFormulaInput(event.target);
  formulaChanged();
});
form.addEventListener("keydown", event => {
  if (event.isComposing || event.keyCode === 229 || event.ctrlKey || event.altKey || event.metaKey) return;
  if (event.target.matches('input[name="formula"]')) {
    previousGroup = null;
    if (event.key === "+" || event.key === "＋") {
      event.preventDefault();
      setActive(event.target, false);
      advanceSlot();
      return;
    }
  }
  if (event.key === "Enter" && event.target.matches("input")) {
    event.preventDefault();
    if (!submit.disabled) form.requestSubmit();
  }
});
materials.addEventListener("focusin", event => {
  if (event.target.matches('input[name="formula"]')) setActive(event.target, false);
});
materials.addEventListener("click", event => {
  if (event.target.matches('input[name="formula"]')) {
    setActive(event.target, false);
    replacementTarget = event.target.value.trim() ? event.target : null;
    previousGroup = null;
    return;
  }
  const button = event.target.closest(".remove-material");
  if (!button) return;
  const row = button.closest(".material-row");
  if (rows().length <= 1) return;
  const focusRow = row.nextElementSibling || row.previousElementSibling;
  previousGroup = replacementTarget = null;
  row.remove();
  setActive(field(focusRow, "formula"));
  formulaChanged();
});
$("add-material").onclick = () => {
  setActive(field(addMaterial(), "formula"));
  formulaChanged();
};
$("reset-form").onclick = resetForm;

function readBulkInput(input) {
  const text = normalizeFormula(input).trim();
  const formula = "[A-Z][A-Za-z0-9()\\[\\]·]*";
  const acidified = new RegExp(
    "^(" + formula + ")\\s*(?:能|可)?与\\s*(热的|加热的)?\\s*(?:经|用)\\s*"
    + "(稀硫酸|硫酸|盐酸|硝酸|" + formula + ")\\s*酸化(?:的)?\\s*"
    + "(" + formula + ")\\s*(?:水)?溶液\\s*反应\\s*,\\s*(?:生成|得到)\\s*([^,。]+)"
  ).exec(text);
  if (acidified) {
    const [, first, heat, acid, second, products] = acidified;
    const acidFormulas = {"稀硫酸": "H2SO4", "硫酸": "H2SO4", "盐酸": "HCl", "硝酸": "HNO3"};
    return {
      formulas: [first, second, acidFormulas[acid] || acid],
      temperature: heat ? "加热" : "",
      products: products.trim(),
      concentration: acid === "稀硫酸" ? "稀" : "",
    };
  }
  // The plus after an explicit charge exponent belongs to that ion.
  const separators = /[\r\n,、;]|(?<!\^\d*)\+(?=[ \t_]*(?!\((?:aq|s|l|g)\))[A-Z(\[])/u;
  return {formulas: text.split(separators)
    .map(part => part.trim().replace(/^_+\s*/, "")).filter(Boolean)};
}

const bulkInput = $("bulk-formulas");
const bulkPreview = $("bulk-preview");
const bulkApply = $("apply-bulk");
let pendingBulkInput = "";

function resetBulkPreview() {
  pendingBulkInput = "";
  bulkPreview.hidden = true;
  bulkApply.textContent = "添加到清单";
}

bulkInput.addEventListener("input", resetBulkPreview);
bulkApply.onclick = () => {
  const {formulas, temperature, products, concentration} = readBulkInput(bulkInput.value);
  if (!formulas.length) {
    status.textContent = "请先粘贴化学式。";
    bulkInput.focus();
    return;
  }
  if (products && pendingBulkInput !== bulkInput.value) {
    pendingBulkInput = bulkInput.value;
    bulkPreview.textContent = formulas.map(displayFormula).join(" + ")
      + (temperature ? "，" + temperature : "") + "。题目给出 " + products + "。";
    bulkPreview.hidden = false;
    bulkApply.textContent = "确认添加";
    return;
  }
  previousGroup = replacementTarget = null;
  let firstInput;
  for (const [index, formula] of formulas.entries()) {
    const row = rows().find(candidate => !hasFormula(candidate)) || addMaterial();
    const input = field(row, "formula");
    input.value = displayFormula(formula);
    if (concentration && index === formulas.length - 1) {
      field(row, "concentration").value = concentration;
    }
    firstInput ||= input;
  }
  if (products) {
    if (temperature) $("temperature").value = temperature;
    $("medium").value = "水溶液";
    $("conditions").open = true;
  }
  bulkInput.value = "";
  resetBulkPreview();
  const details = bulkInput.closest("details");
  if (details) details.open = false;
  setActive(firstInput);
  formulaChanged();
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
let reagents = [];
let reagentCategory = "";

function addReagent(entry, focus = false) {
  const selected = replacementTarget && materials.contains(replacementTarget)
    ? replacementTarget.closest(".material-row") : null;
  const row = selected || rows().find(candidate => !hasFormula(candidate)) || addMaterial();
  const input = field(row, "formula");
  previousGroup = replacementTarget = null;
  input.value = displayFormula(entry.formula);
  input.setSelectionRange(input.value.length, input.value.length);
  field(row, "concentration").value = entry.concentration || "";
  field(row, "amount").value = "";
  if (entry.concentration) {
    const details = field(row, "concentration").closest("details");
    if (details) details.open = true;
  }
  setActive(input, focus);
  formulaChanged();
  reagentSelection.textContent = `已将 ${entry.name || entry.formula} 填入反应物 ${rows().indexOf(row) + 1}。`;
}

if (keyboard) {
  // Keep the input's selection while a pointer activates a soft key.
  keyboard.addEventListener("pointerdown", event => {
    if (event.target.closest("button") && event.button === 0) event.preventDefault();
  });
  keyboard.addEventListener("click", event => {
    const button = event.target.closest("button[data-key], button[data-reagent], button[data-action]");
    if (!button) return;
    const focusInput = event.detail > 0 && document.activeElement === activeFormula;
    const {key, reagent, action} = button.dataset;
    if (reagent) addReagent({formula: reagent}, focusInput);
    else if (key) insertKey(key, focusInput);
    else if (action === "prev") moveSlot(-1);
    else if (action === "next") moveSlot(1);
    else if (action === "advance") advanceSlot();
    else if (action === "backspace" || action === "clear") editActive(action, focusInput);
    else if (action === "reset") resetForm();
    else if (action === "predict" && !submit.disabled) form.requestSubmit();
  });
}

document.addEventListener("pointerdown", event => {
  if (!event.target.closest('input[name="formula"], #reagent-library, #chem-keyboard')) {
    replacementTarget = null;
  }
});

function renderReagentCategories() {
  const categories = new Set(reagents.map(entry => entry.category));
  const commonCategories = ["酸", "碱", "盐", "单质", "氧化物"];
  const order = [...commonCategories.filter(category => categories.delete(category)), ...categories];
  for (const category of ["", ...order]) {
    const button = node("button", "button button-outline", category || "全部");
    button.type = "button";
    button.setAttribute("aria-controls", "reagent-list");
    button.setAttribute("aria-pressed", String(category === reagentCategory));
    button.onclick = () => {
      reagentCategory = category;
      for (const filter of reagentCategories.children) {
        filter.setAttribute("aria-pressed", String(filter === button));
      }
      renderReagents();
    };
    reagentCategories.append(button);
  }
}

function renderReagents() {
  const term = normalize(reagentSearch.value).toLowerCase();
  const matches = reagents.filter(entry =>
    (!reagentCategory || entry.category === reagentCategory) &&
    [entry.name, entry.formula, ...(entry.aliases || [])]
      .some(value => normalize(value).toLowerCase().includes(term))
  );
  const items = document.createDocumentFragment();
  reagentCount.textContent = term || reagentCategory ? `${matches.length} 条匹配` : `${reagents.length} 条试剂`;
  for (const entry of matches) {
    const button = node("button", "reagent-item");
    button.type = "button";
    button.setAttribute("aria-label", `添加 ${entry.name}`);
    button.append(chemicalText(node("span", "reagent-formula"), entry.formula));
    button.append(node("span", "reagent-name", entry.name));
    button.onclick = () => addReagent(entry);
    items.append(button);
  }
  if (!matches.length) items.append(node("p", "meta", "没有匹配的试剂。"));
  reagentList.replaceChildren(items);
  reagentList.scrollTop = 0;
}

reagentSearch.addEventListener("input", () => {
  if (reagents.length) renderReagents();
});
async function loadReagents() {
  try {
    const response = await fetch(reagentList.dataset.catalog);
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
