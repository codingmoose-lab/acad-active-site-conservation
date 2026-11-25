import json
from pathlib import Path

from acad_active_site_conservation.availability_audit import audit, compact_lines

result = audit(Path("config/candidates.json"), Path("results/availability"))
print("===== ACAD CANDIDATE AVAILABILITY =====")
for line in compact_lines(result):
    print(line)

data = json.loads(
    Path("results/availability/candidate_availability.json").read_text(encoding="utf-8")
)
print("===== ACAD CANDIDATE SUMMARY =====")
print(f"groups={len(data['candidate_groups'])}")
for group in data["candidate_groups"]:
    print(f"[{group['group_id']}] reviewed_query_count={group['reviewed_query_count']}")
    for entry in group["seed_entries"]:
        print(
            " ".join(
                [
                    f"accession={entry['accession']}",
                    f"length={entry['sequence_length']}",
                    f"pdb_count={entry['pdb_count']}",
                    f"references={entry['reference_count']}",
                    f"catalytic_comments={entry['catalytic_activity_comment_count']}",
                    f"cofactor_comments={entry['cofactor_comment_count']}",
                    f"kinetics_comments={entry['kinetics_comment_count']}",
                    f"site_features={entry['binding_or_active_feature_count']}",
                ]
            )
        )
        print("pdb_ids=" + ",".join(entry["pdb_ids"][:20]))
print("manual_check_required=true")
print("output=results/availability/candidate_availability.json")
