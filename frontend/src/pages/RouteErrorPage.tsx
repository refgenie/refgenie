import { useEffect } from 'react';
import { isRouteErrorResponse, useRouteError } from 'react-router-dom';
import { TelltaleFeedback } from '../components/common/TelltaleFeedback';
import { reportRouteError } from '../services/telltale';

/**
 * Top-level boundary for render errors. Backend 500s arrive as JSON and are
 * handled by ErrorState; this catches everything React throws.
 */
export function RouteErrorPage() {
  const error = useRouteError();
  const message = isRouteErrorResponse(error)
    ? `${error.status} ${error.statusText}`
    : error instanceof Error
      ? error.message
      : 'Unknown error';

  useEffect(() => reportRouteError(error, message), [error, message]);

  return (
    <div className="rg-state rg-state--error" role="alert">
      <h1 className="text-2xl font-semibold mb-2">Something went wrong</h1>
      <p className="text-sm">{message}</p>
      <TelltaleFeedback label="Tell us what happened" className="rg-btn mt-4" />
    </div>
  );
}
