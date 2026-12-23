import { Badge } from '../common/Badge';

export interface ExternalBadgeProps {
  /** `AssetResponse.external`: only `true` shows the badge. */
  external: boolean | undefined;
}

/** Marks an asset whose files are the user's own, linked in with `refgenie add --link`. */
export function ExternalBadge({ external }: ExternalBadgeProps) {
  if (!external) return null;
  return (
    <Badge title="These files are kept outside refgenie, which does not control them">
      external
    </Badge>
  );
}
