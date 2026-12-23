import { Badge } from '../common/Badge';

export interface FilesMissingBadgeProps {
  /** `AssetResponse.files_present`: only `false` shows the badge. */
  present: boolean | null | undefined;
}

/** Marks an asset the local catalog lists but whose folder is gone from disk. */
export function FilesMissingBadge({ present }: FilesMissingBadgeProps) {
  if (present !== false) return null;
  return (
    <Badge variant="danger" title="Listed in the catalog, but its folder is gone from disk">
      files missing
    </Badge>
  );
}
