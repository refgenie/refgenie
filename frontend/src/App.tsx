import { useEffect, useMemo } from 'react';
import { RouterProvider, createBrowserRouter } from 'react-router-dom';
import { createRoutes } from './app/routes';
import { useUiConfig } from './hooks/useUiConfig';
import { setTelltaleRoute } from './services/telltale';

export function App() {
  const config = useUiConfig();
  // `root_path` becomes the router basename, for sub-path deployments.
  const router = useMemo(
    () =>
      createBrowserRouter(createRoutes(config), {
        basename: config.root_path || '/',
      }),
    [config],
  );
  useEffect(() => {
    // The route pattern (/genomes/:digest), never the real URL.
    const report = (matches: { route: { path?: string } }[]) =>
      setTelltaleRoute(
        '/' +
          matches
            .map((m) => (m.route.path ?? '').replace(/^\/|\/$/g, ''))
            .filter(Boolean)
            .join('/'),
      );
    report(router.state.matches);
    return router.subscribe((state) => report(state.matches));
  }, [router]);
  return <RouterProvider router={router} />;
}
