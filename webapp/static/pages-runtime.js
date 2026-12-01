(() => {
  let worker;
  let nextId = 0;
  const pending = new Map();

  function reset(error) {
    if (worker) worker.terminate();
    worker = undefined;
    for (const request of pending.values()) {
      clearTimeout(request.timeout);
      request.reject(error);
    }
    pending.clear();
  }

  window.chemRequest = (route, payload = {}) => {
    if (!worker) {
      worker = new Worker(new URL("engine-worker.js", document.baseURI));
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
        reset(new Error("浏览器引擎没有及时响应，请重试。"));
      }, 30000);
      pending.set(id, {resolve, reject, timeout});
      worker.postMessage({id, route, payload});
    });
  };
})();
