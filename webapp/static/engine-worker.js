/* global loadPyodide */
importScripts("./runtime/pyodide.js");

async function loadEngine() {
  const archiveUrl = new URL("./chemengine.zip", self.location.href);
  archiveUrl.search = self.location.search;
  const [python, response] = await Promise.all([
    loadPyodide({indexURL: new URL("./runtime/", self.location.href).href}),
    fetch(archiveUrl)
  ]);
  if (!response.ok) throw new Error("引擎文件加载失败");
  python.unpackArchive(await response.arrayBuffer(), "zip");
  const api = python.pyimport("webapp.api");
  const request = api.browser_request.copy();
  api.destroy();
  return request;
}

let engine;
self.onmessage = async ({data: {id, route, payload}}) => {
  try {
    engine ??= loadEngine();
    const request = await engine;
    const result = route === "ready" ? true : JSON.parse(request(route, JSON.stringify(payload)));
    self.postMessage({id, result});
  } catch (error) {
    engine = undefined;
    console.error(error);
    self.postMessage({id, error: "浏览器引擎暂时无法使用，请重试或刷新网页。"});
  }
};
