use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use spaceenv::{
    magnetic::MagneticModel,
    radiation::{Ae8Ap8Map, Ae8Ap8Model},
};
use std::{collections::BTreeMap, fs::File, io::Read};

pub struct Registered<T> {
    pub model: T,
    pub identity: Value,
}

#[derive(Default)]
pub struct Inputs {
    pub magnetic: BTreeMap<String, Registered<MagneticModel>>,
    pub radiation: BTreeMap<String, Registered<Ae8Ap8Map>>,
}

impl Inputs {
    pub fn load(arguments: &[String]) -> Result<Self, Box<dyn std::error::Error>> {
        let mut inputs = Self::default();
        if !arguments.len().is_multiple_of(2) {
            return Err("each input flag requires ID=PATH; see --help".into());
        }
        for pair in arguments.as_chunks::<2>().0 {
            let flag = pair[0].as_str();
            let model = match flag {
                "--cof" => None,
                "--ae8min" => Some(Ae8Ap8Model::Ae8Min),
                "--ae8max" => Some(Ae8Ap8Model::Ae8Max),
                "--ap8min" => Some(Ae8Ap8Model::Ap8Min),
                "--ap8max" => Some(Ae8Ap8Model::Ap8Max),
                _ => return Err("unknown input flag; see --help".into()),
            };
            let (id, path) = pair[1].split_once('=').ok_or("expected ID=PATH")?;
            if id.is_empty()
                || id.len() > 64
                || !id
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"_-".contains(&b))
                || inputs.magnetic.contains_key(id)
                || inputs.radiation.contains_key(id)
            {
                return Err(
                    "input IDs must be unique ASCII letters/digits/_/-, length 1..64".into(),
                );
            }
            // The exact bytes parsed are the exact bytes identified. Limit allocations.
            let mut bytes = Vec::new();
            File::open(path)?
                .take(128 * 1024 * 1024 + 1)
                .read_to_end(&mut bytes)?;
            if bytes.len() > 128 * 1024 * 1024 {
                return Err("input exceeds 128 MiB".into());
            }
            let text = std::str::from_utf8(&bytes)?;
            let mut identity = json!({"id": id, "sha256": Sha256::digest(&bytes).iter().map(|b| format!("{b:02x}")).collect::<String>(), "bytes": bytes.len()});
            if let Some(model) = model {
                let map = Ae8Ap8Map::parse_ascii(model, text)?;
                identity["model"] = json!(format!("{model:?}"));
                identity["energy_nodes_mev"] = json!(map.energy_nodes_mev());
                inputs.radiation.insert(
                    id.into(),
                    Registered {
                        model: map,
                        identity,
                    },
                );
            } else {
                let field = MagneticModel::parse(text)?;
                identity["model"] = json!(field.name());
                identity["format"] = json!(format!("{:?}", field.format()));
                identity["validity_decimal_year"] = json!(field.validity());
                identity["geodetic_height_range_km"] = json!(field.height_range_km());
                inputs.magnetic.insert(
                    id.into(),
                    Registered {
                        model: field,
                        identity,
                    },
                );
            }
        }
        Ok(inputs)
    }
}
