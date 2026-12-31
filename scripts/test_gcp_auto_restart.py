"""Runs gcp_auto_restart.yaml against a made-up Compute Engine and checks when it starts the machine.

This is a small stand-in for Google's Workflows: it knows only the steps and functions that this workflow uses. It
tests the decisions, not whether Google accepts the file (`auto-restart on` finds that out when it installs it).
"""
import pathlib, re
from datetime import datetime, timezone
from types import SimpleNamespace
import yaml

FLOW = yaml.safe_load(pathlib.Path(__file__).with_name("gcp_auto_restart.yaml").read_text())["main"]
VM = "https://compute.googleapis.com/compute/v1/projects/p/zones/z/instances/vm"
NOW = 1_800_000_000


class Map(dict):
    __getattr__ = dict.__getitem__


class HttpError(Exception):
    pass


def wrap(x):
    if isinstance(x, dict):
        return Map({k: wrap(v) for k, v in x.items()})
    return [wrap(v) for v in x] if isinstance(x, list) else x


def get(m, keys):
    for k in keys if isinstance(keys, list) else [keys]:
        m = m.get(k) if isinstance(m, dict) else None
    return m


FUNCTIONS = {
    "true": True, "false": False, "null": None, "default": lambda x, y: y if x is None else x,
    "map": SimpleNamespace(get=get), "math": SimpleNamespace(max=max),
    "sys": SimpleNamespace(now=lambda: NOW + 0.5, get_env=lambda name: {"GOOGLE_CLOUD_PROJECT_ID": "p"}[name]),
    "text": SimpleNamespace(match_regex=lambda s, r: bool(re.search(r, s))),
    "time": SimpleNamespace(parse=lambda s: datetime.fromisoformat(s).timestamp(),
                format=lambda t: datetime.fromtimestamp(t, timezone.utc).isoformat()),
}


def value(x, names):
    if isinstance(x, dict):
        return Map({k: value(v, names) for k, v in x.items()})
    if isinstance(x, list):
        return [value(v, names) for v in x]
    if isinstance(x, str) and x.startswith("${"):
        assert len(x) <= 400, "Google's limit for one expression"
        return eval(x[2:-1], {"__builtins__": {}, **FUNCTIONS}, names)
    return x


def run(steps, names, http):
    """Returns ("return", value), ("next", step) or None."""
    order = [next(iter(s)) for s in steps]
    i = 0
    while i < len(steps):
        out = step(steps[i][order[i]], names, http)
        if out and out[0] == "next" and out[1] in order:
            i = order.index(out[1])
        elif out:
            return out
        else:
            i += 1


def step(body, names, http):
    assert set(body) <= {"assign", "try", "except", "switch", "condition", "raise", "return", "next", "call", "args", "result", "for"}, body
    if "try" in body:
        try:
            return step(body["try"], names, http)
        except HttpError as e:
            names[body["except"]["as"]] = wrap({"code": e.args[0]})
            return run(body["except"]["steps"], names, http)
    if "raise" in body:
        raise HttpError(value(body["raise"], names)["code"])
    if "for" in body:
        loop = body["for"]
        for item in value(loop["in"], names):
            names[loop["value"]] = item
            out = run(loop["steps"], names, http)
            if out and out != ("next", "continue"):
                return out
        return None
    for case in body.get("switch", []):
        if value(case["condition"], names):
            return step(case, names, http)
    for pair in body.get("assign", []):
        for k, v in pair.items():
            *path, last = k.split(".")
            target = names
            for part in path:
                target = target[part]
            target[last] = value(v, names)
    if "call" in body:
        assert body["args"]["auth"] == {"type": "OAuth2"}
        names[body.get("result", "_")] = Map(body=wrap(http(body["call"], value(body["args"], names))))
    if "return" in body:
        return "return", value(body["return"], names)
    return ("next", body["next"]) if "next" in body else None


def stamp(seconds):
    return datetime.fromtimestamp(seconds, datetime.fromisoformat("2027-01-01T00:00:00-08:00").tzinfo).isoformat(timespec="milliseconds")


def case(stops, started, status="TERMINATED", deadline=NOW + 86400, check=False, boot=None, code=None, start_code=None, says=""):
    """stops: (operation type, seconds before now[, machine id]), in any order. They come back one per page."""
    calls = []

    def http(method, args):
        calls.append(method)
        if method == "http.post":
            assert args["url"] == VM + "/start"
            if start_code:
                raise HttpError(start_code)
            return {}
        if args["url"] == VM:
            if code:
                raise HttpError(code)
            start = {"lastStartTimestamp": stamp(NOW - boot)} if boot else {}
            return start | {"id": "7", "status": status, "selfLink": VM, "scheduling": {"terminationTime": stamp(deadline)} if deadline else {}}
        assert args["url"].endswith("/zones/z/operations")
        assert args["query"]["filter"] == f'targetLink="{VM}" AND operationType!="start"'
        page = int(args["query"].get("pageToken", 0))
        assert args["query"].get("pageToken") != ""
        out = {"nextPageToken": str(page + 1)} if page < len(stops) else {}
        if page:  # The first page is empty, as filtered lists can be.
            kind, ago, *vm = stops[page - 1]
            out["items"] = [{"operationType": kind, "insertTime": stamp(NOW - ago), "targetId": vm[0] if vm else "7"}]
        return out

    args = {"vm": "vm", "zone": "z"} | ({"check": True} if check else {})
    try:
        said = run(FLOW["steps"], {"args": wrap(args)}, http)[1]
    except HttpError as e:
        said = f"error {e.args[0]}"
    assert calls.count("http.post") == started and says in said, (stops, status, calls, said)
    return calls


GOOGLE, ITSELF, OWNER = "compute.instances.preempted", "compute.instances.guestTerminate", "stop"

case([(GOOGLE, 60)], True, says="by Google")
case([("insert", 9000), ("setMetadata", 10), (GOOGLE, 60)], True)
case([(GOOGLE, 5000), (GOOGLE, 60), (GOOGLE, 900)], True)
case([("compute.instances.hostError", 60)], True)
case([(OWNER, 5000), (GOOGLE, 60)], True)  # Stopped by hand once, started again, then taken back.
case([(ITSELF, 5000), (GOOGLE, 60)], True)
case([(GOOGLE, 60), (ITSELF, 40)], True)  # Shutting down for Google, noted twice.
case([(GOOGLE, 60), (ITSELF, 70)], True)
case([(GOOGLE, 5000), (ITSELF, 60)], False, says="run ended or failed")
case([(GOOGLE, 250), (ITSELF, 60)], False, boot=200, says="run ended or failed")  # Started, and finished within minutes.
case([(GOOGLE, 100), (ITSELF, 90)], True, boot=9000)
case([(GOOGLE, 100), (ITSELF, 90)], True, boot=30)  # A start that failed, if Google notes those too.
case([(GOOGLE, 5000), (OWNER, 60)], False, says="not by Google")
case([(GOOGLE, 60), (OWNER, 30)], False)  # `stop`, after Google already had the machine.
case([(GOOGLE, 5000), ("compute.instances.somethingNew", 60)], False)
case([], False, says="shows no stop")
case([(GOOGLE, 60, "6")], False)  # An earlier machine with the same name.
# The hard stop time.
case([(GOOGLE, 60)], False, deadline=NOW - 1, says="has come")
case([(GOOGLE, 60)], False, deadline=NOW + 300, says="has come")
case([(GOOGLE, 60)], True, deadline=NOW + 900)
case([(GOOGLE, 60)], False, deadline=None, says="no hard stop time")
# Nothing to do, in one request, for a machine that runs or is on its way.
for state in ["RUNNING", "STOPPING", "PROVISIONING", "STAGING"]:
    assert len(case([(GOOGLE, 60)], False, status=state)) == 1
case([], False, code=404, says="no such machine")
case([], False, code=403, says="error 403")
case([(GOOGLE, 60)], 1, start_code=503, says="error 503")
# A check never starts anything, and says what it would do.
case([(GOOGLE, 60)], False, check=True, says="so it gets started again")
case([(GOOGLE, 60)], False, check=True, status="RUNNING", says="The machine is RUNNING. The last stop")
