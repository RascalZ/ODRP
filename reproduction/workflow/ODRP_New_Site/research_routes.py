"""Read-only research views for the local P2 edition."""
import importlib
import json
from pathlib import Path

from flask import abort, jsonify, request

ROOT = Path(__file__).resolve().parent.parent
QUAL = ROOT / "02_数据质控与准入"
P2 = ROOT / "05_论文与图表/07_P2修订候选稿"
HANDLERS = {"bulk": "research_bulk", "cell": "research_cell", "scorer": "research_scorer", "drift": "research_drift"}


def eligibility():
    repair = json.loads((QUAL / "current_repair_release.json").read_text("utf-8-sig"))
    scores = json.loads((ROOT / "1130_New/current_singscore_release.json").read_text("utf-8-sig"))
    errata = json.loads((QUAL / repair["active_eligibility_errata"]).read_text("utf-8-sig"))
    manifest = json.loads((P2 / "release_manifest.json").read_text("utf-8-sig"))
    if (scores["release"] != "singscore_input_eligibility_20261202_v2"
            or manifest["release_id"] != "odrp-P2-20261203"
            or repair["release"] != "expression_identity_scoring_pilot_20261104"
            or any(gate != "HOLD_FOR_SCIENTIFIC_VALIDATION" for gate in
                   (repair["scientific_method_gate"], scores["method_gate"], manifest["method_gate"]))
            or errata["overrides"]["GSE131640"]["target_PDO_or_tumor_tissue_candidate"]
            or scores["allow_production_website_import"] or repair["allow_production_website_import"]):
        raise RuntimeError("The research views require review against the current eligibility release.")
    return {"release": manifest["release_id"], "scope": "Local exploratory analyses",
            "gate": manifest["method_gate"], "expression": scores["release"],
            "profiled": scores["current_expression_records"], "qualified_scores": scores["qualified_expression_drug_scores"]}


def register_research(app):
    @app.get("/api/research/eligibility")
    def research_eligibility():
        return jsonify(eligibility())

    @app.route("/api/research/<area>/<path:operation>", methods=["GET", "POST"])
    def research_view(area, operation):
        if area not in HANDLERS:
            abort(404)
        if request.method == "POST" and (area, operation) != ("scorer", "evaluate"):
            abort(405)
        if request.method == "POST":
            if not request.content_length or request.content_length > 65536:
                abort(400, description="The signature must fit within 64 KiB.")
            params = request.get_json(silent=True)
            if not isinstance(params, dict):
                abort(400, description="A JSON signature object is required.")
        else:
            if len(request.query_string) > 16000:
                abort(400, description="The research query is too long.")
            params = request.args.to_dict()
        try:
            eligibility()
            handler = importlib.import_module(HANDLERS[area])
            result = handler.route(request.path, params)
        except ValueError as error:
            abort(400, description=str(error))
        except (FileNotFoundError, RuntimeError) as error:
            app.logger.warning("Research view unavailable: %s", error)
            return jsonify(error="The local release files for this view are unavailable or require verification."), 503
        if result is None:
            abort(404)
        return jsonify(result)
