from concurrent.futures import ThreadPoolExecutor
import logging


class Service:
    def __init__(self, store, engine, work):
        self.store, self.engine, self.work = store, engine, work
        self.executor = ThreadPoolExecutor(max_workers=1, thread_name_prefix="coi-analysis")

    def start(self):
        for identifier in self.store.recover():
            self.enqueue(identifier)

    def enqueue(self, identifier):
        self.executor.submit(self.run, identifier)

    def run(self, identifier):
        try:
            job = self.store.get(identifier)
            self.store.update(identifier, "running", "preparing")
            result = self.engine(job, self.work / "runs" / identifier,
                                 lambda stage: self.store.update(identifier, "running", stage))
            self.store.update(identifier, "succeeded", "completed", result=result)
        except Exception as exc:
            logging.exception("Analysis failed: %s", identifier)
            # Full diagnostics stay in local server logs; do not return local paths/commands.
            self.store.update(identifier, "failed", "failed", error=f"分析失败（{type(exc).__name__}），请检查本地日志及BLAST安装。")

    def close(self):
        self.executor.shutdown(wait=True)
