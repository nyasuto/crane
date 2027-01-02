"""skip の数を監視する。文献ゲートが黙って skip され続けるのを防ぐ（issue #55）。"""

import os


def pytest_sessionfinish(session, exitstatus):
    """環境変数 CRANE_MAX_SKIPS を超えて skip されたら失敗にする（CI で設定）。"""
    limit = os.environ.get("CRANE_MAX_SKIPS")
    reporter = session.config.pluginmanager.get_plugin("terminalreporter")
    if limit is None or reporter is None:
        return
    skipped = len(reporter.stats.get("skipped", []))
    if skipped > int(limit):
        reporter.write_line(f"ERROR: {skipped} skipped > CRANE_MAX_SKIPS={limit}", red=True)
        session.exitstatus = 1
