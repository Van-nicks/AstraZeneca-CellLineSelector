# CellLineSelector frontend

The React + TypeScript frontend is served by Vite during development and built into the
production bundle used by the Docker image.

From this directory:

```bash
npm ci
npm run dev
```

Create a production build with `npm run build`; run the configured Oxlint checks with
`npm run lint`. The frontend needs a running backend to use application data and AI features.
See the [repository README](../README.md) for setup requirements, including external datasets,
and [the deployment note](../docs/DEPLOYMENT.md) for the historical hosted version.
