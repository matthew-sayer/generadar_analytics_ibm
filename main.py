from fastapi import FastAPI, Request, Depends, HTTPException, Security
from fastapi.security.api_key import APIKeyHeader
from mcp.server.sse import SseServerTransport
from starlette.routing import Mount
import uvicorn
import dotenv
from shared_mcp_object import mcp, register_all_tools
import os

dotenv.load_dotenv()

# Load API key from environment variable
API_KEY = os.getenv("API_KEY")
if not API_KEY:
    raise RuntimeError("API_KEY environment variable is not set.")

# Define API key header
api_key_header = APIKeyHeader(name="X-API-Key", auto_error=False)

# Dependency to verify API key
def verify_api_key(api_key: str = Security(api_key_header)):
    if api_key != API_KEY:
        raise HTTPException(status_code=401, detail="Invalid API Key")
    return api_key

tools_count = register_all_tools()
print(f"Registered tools from {tools_count} modules")

app = FastAPI(docs_url=None, redoc_url=None, dependencies=[Depends(verify_api_key)])
sse = SseServerTransport("/messages/")
app.router.routes.append(Mount("/messages", app=sse.handle_post_message))

@app.get("/sse")
async def handle_sse(request: Request, api_key: str = Depends(verify_api_key)): 
    async with sse.connect_sse(request.scope, request.receive, request._send) as (
        read_stream,
        write_stream,
    ):
        init_options = mcp._mcp_server.create_initialization_options()

        await mcp._mcp_server.run(
            read_stream,
            write_stream,
            init_options,
        )


if __name__ == "__main__":
    uvicorn.run(app, host="0.0.0.0", port=8050)