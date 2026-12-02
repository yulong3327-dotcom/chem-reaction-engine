(() => {
  const workerUrl = new URL("engine-worker.js", document.currentScript.src);
  workerUrl.search = new URL(document.currentScript.src).search;
  let worker;
  let warmup;
  let nextId = 0;
  const pending = new Map();

  function reset(error) {
    if (worker) worker.terminate();
    worker = undefined;
    warmup = undefined;
    for (const request of pending.values()) {
      clearTimeout(request.timeout);
      request.reject(error);
    }
    pending.clear();
  }

  function send(route, payload, timeoutMs) {
    if (!worker) {
      worker = new Worker(workerUrl);
      worker.onmessage = ({data}) => {
        const request = pending.get(data.id);
        if (!request) return;
        pending.delete(data.id);
        clearTimeout(request.timeout);
        if (data.error) request.reject(new Error(data.error));
        else request.resolve(data.result);
      };
      worker.onerror = () => reset(new Error("浏览器引擎加载失败，请刷新网页再试。"));
    }

    return new Promise((resolve, reject) => {
      const id = ++nextId;
      const timeout = setTimeout(() => {
        const message = route === "ready"
          ? "浏览器引擎加载超时，请重试。"
          : "浏览器引擎没有及时响应，请重试。";
        reset(new Error(message));
      }, timeoutMs);
      pending.set(id, {resolve, reject, timeout});
      worker.postMessage({id, route, payload});
    });
  }

  window.chemReady = () => {
    warmup ??= send("ready", {}, 180000).catch(error => {
      warmup = undefined;
      throw error;
    });
    return warmup;
  };
  window.chemRequest = async (route, payload = {}) => {
    await window.chemReady();
    return send(route, payload, 30000);
  };
  window.chemReady().catch(() => {});
})();
