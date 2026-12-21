//! Standalone stdio adapter; scientific evaluation stays in the Rust library.
mod inputs;
mod server;

use rmcp::{transport::stdio, ServiceExt};

#[tokio::main]
async fn main() -> Result<(), Box<dyn std::error::Error>> {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    if arguments == ["--version"] {
        println!("spaceenv-mcp {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }
    if arguments == ["--help"] {
        println!("spaceenv-mcp [--cof ID=PATH] [--ae8min ID=PATH] [--ae8max ID=PATH] [--ap8min ID=PATH] [--ap8max ID=PATH]\nRegisters read-only local inputs at startup. No datasets are bundled or downloaded.\nRun without arguments for capabilities and data-independent models. Stdio is reserved for MCP messages.");
        return Ok(());
    }
    let inputs = inputs::Inputs::load(&arguments)?;
    let service = server::SpaceEnvServer::new(inputs).serve(stdio()).await?;
    service.waiting().await?;
    Ok(())
}
