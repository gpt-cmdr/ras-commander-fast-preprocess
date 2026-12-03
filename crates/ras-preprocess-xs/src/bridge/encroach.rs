//! Plan encroachments that reach a bridge record.
//!
//! Run field A is copied from a
//! per-node record whose method word is very likely the node's encroachment
//! method, and whose value word is its first encroachment value. The terms
//! of the native routines that use it are absent on every current fixture,
//! where field B = field C = 0. So a plan that puts an encroachment of method 1
//! on a bridge node is refused: Rust treats field A as undefined.

/// One `Encroach Node=` entry of a plan file.
#[derive(Clone, Debug, PartialEq)]
pub struct EncroachmentNode {
    pub river: String,
    pub reach: String,
    pub station: String,
    pub method: i32,
}

/// The `Encroach Node=` entries of plan text: river and reach from the
/// preceding `Encroach River=` and `Encroach Reach=`, the method from the
/// first field of the line after the node.
pub fn encroachment_nodes(plan: &str) -> Vec<EncroachmentNode> {
    let (mut river, mut reach) = (String::new(), String::new());
    let mut out = Vec::new();
    let mut lines = plan.lines().peekable();
    while let Some(line) = lines.next() {
        if let Some(v) = line.strip_prefix("Encroach River=") {
            river = v.trim().to_owned();
        } else if let Some(v) = line.strip_prefix("Encroach Reach=") {
            reach = v.trim().to_owned();
        } else if let Some(v) = line.strip_prefix("Encroach Node=") {
            let method = lines
                .peek()
                .and_then(|l| l.split_whitespace().next())
                .and_then(|f| f.parse().ok())
                .unwrap_or(0);
            out.push(EncroachmentNode {
                river: river.clone(),
                reach: reach.clone(),
                station: v.trim().trim_end_matches('*').trim().to_owned(),
                method,
            });
        }
    }
    out
}

/// Why a bridge (`"River, Reach (RS)"`) is refused under this plan, if it is.
pub fn encroachment_refusal(plan: &str, bridge_id: &str) -> Option<String> {
    let node = encroachment_nodes(plan).into_iter().find(|n| {
        format!("{}, {} ({})", n.river, n.reach, n.station) == bridge_id && n.method == 1
    })?;
    Some(format!(
        "plan encroachment method {} at bridge node {}: sets run +0x274 (bridge +0xe0, +0xec = 1), not implemented",
        node.method, node.station
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    const PLAN: &str = "Encroach Param=-1 ,10,10, 2 \r\nEncroach River=Beaver Creek    \r\nEncroach Reach=Kentwood        \r\nEncroach Node=5.41    \r\n       5       1     1.2\r\nEncroach Node=5.4     \r\n       1     100     200\r\nEncroach Node=5.24*   \r\n       1       1     1.2\r\nFlow Ratio Target=\r\n";

    #[test]
    fn method_one_at_the_bridge_node_is_refused() {
        let nodes = encroachment_nodes(PLAN);
        assert_eq!(nodes.len(), 3);
        assert_eq!(nodes[2].station, "5.24");
        assert!(encroachment_refusal(PLAN, "Beaver Creek, Kentwood (5.4)").is_some());
        assert!(encroachment_refusal(PLAN, "Beaver Creek, Kentwood (5.41)").is_none());
        // UnsteadyEncroachment p02 puts method 5 on every node, the bridge
        // included: field C stays 0.
        let p02 = PLAN.replace("       1     100     200", "       5       1     1.2");
        assert!(encroachment_refusal(&p02, "Beaver Creek, Kentwood (5.4)").is_none());
    }
}
