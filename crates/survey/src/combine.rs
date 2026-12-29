//! Take over the finished sections of another run folder, such as one that somebody else computed.

use crate::manifest::{self, Section, Todo};
use crate::store::Store;
use crate::tables;
use anyhow::{Context, Result};

#[derive(Debug, Default, PartialEq, Eq)]
pub struct Combined {
    pub added: usize,
    /// Done here already.
    pub had: usize,
    /// Made with other settings or another version, or damaged.
    pub unfit: usize,
}

pub fn combine(into: &dyn Store, plan: &[Section], recipe: &str, from: &dyn Store) -> Result<Combined> {
    let (ours, theirs) = (manifest::read(into)?, manifest::read(from)?);
    let mut out = Combined::default();
    for s in plan {
        let Some(e) = theirs.get(&s.id) else { continue };
        // The names come from somebody else's file, so only those that this program would write are followed.
        let known = tables::paths(&s.id);
        let named = !e.outputs.is_empty() && e.outputs.iter().all(|o| known.contains(&o.0));
        if manifest::todo(into, s, ours.get(&s.id), recipe)? == Todo::Done {
            out.had += 1;
        } else if !named || manifest::todo(from, s, Some(e), recipe)? != Todo::Done {
            out.unfit += 1;
        } else {
            for old in known.iter().filter(|k| !e.outputs.iter().any(|o| o.0 == **k)) {
                into.remove(old)?;
            }
            for (name, _) in &e.outputs {
                into.put(name, &from.get(name)?.with_context(|| format!("{name} disappeared"))?)?;
            }
            e.write(into)?;
            out.added += 1;
        }
    }
    Ok(out)
}
