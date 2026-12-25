def main():
    import argparse
    import uvicorn
    parser = argparse.ArgumentParser(description="Run the local COI research workbench")
    parser.add_argument("--port", type=int, default=8787)
    args = parser.parse_args()
    uvicorn.run("fishbarcode.workbench.api:create_app", factory=True, host="127.0.0.1", port=args.port)


if __name__ == "__main__":
    main()
